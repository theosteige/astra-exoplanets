"""Commit an exact calibration or science forecast before pixel access."""
from revisit_pixels import *
from revisit_receipts import entries
from recovery import ACTUAL
from revisit_fit import path
from revisit_score import N_SHIFT
RADII={52005579:.93,44898913:1.37,150428135:1.14,271971130:1.55,420112589:1.67,235678745:1.33,198485881:2.19}
def get_codes():
    scripts='revisit_lock revisit_pixels revisit_score revisit_receipts revisit_field revisit_photometry revisit_fit revisit_data revisit_scan revisit_design revisit_inventory revisit_prior revisit_catalog revisit_release ext_tess_pixels ext_measure ext_forecast k2_fields cut_compare cut_train get_lc local_clock footprint profile_events review mixed_review mixed_search hybrid_ffi hybrid_design mix_fit whiten find harmonics recovery select_stars'.lower().split()
    return [BASE/'src'/(n+'.py')for n in scripts]
def calibration(tic):
    n,p,b,dh=ACTUAL[tic]
    r=float(verify()[2].set_index('tic').loc[tic].rad)
    depth=1.e6*(RADII[tic]/(r*109.076))**2
    return [dict(tic=tic,tag='known'if sg==1 else 'inverted',planet=n,btjd=b,period=p,hours=dh,ingress=.16,depth_ppm=depth,sign=sg,draws=None)for sg in (1,-1)]
def predictions(tic,files,receipts):
    out=[]
    for sg in (1,-1):
        q,=(HERE/'native'/str(tic)).glob(str(sg)+'_*')
        for f in ['seed.json','primary.json','draws.csv','events.csv','sap.json','short.json']:files.add(q/f)
        table=pd.read_csv(q/'draws.csv')
        assert len(table)==2048 and np.all(table.depth_ppm*sg>0)
        a=json.loads((q/'primary.json').read_bytes())
        sn={int(x['SECTOR']):x['sha256']for x in receipts[tic]['visits']}
        assert all(sn[e['sec']]==e['sha256']for e in a['result']['visits'])
        b,p,dh,ig,dp=table.median().to_numpy()
        out.append(dict(tic=tic,tag='dimming'if sg==1 else 'brightening',btjd=b,period=p,hours=dh,ingress=ig,depth_ppm=abs(dp),sign=sg,
            draws=str((q/'draws.csv').relative_to(BASE)),period_95=np.quantile(table.period,[.025,.975]).tolist(),
            discovery=sorted(sn),aggregate=receipts[tic]['aggregate']))
    return out
def lock(name,tics,groups=()):
    x,vis,ctr=verify();training=(name=='known')
    if training:
        assert not tics;tics=list(map(int,ctr.tic))
    assert len(set(tics))==len(tics)and len(tics)>0
    role='calibration'if training else 'reserved';folder=BRANCH/name;planfile=folder/'plan.json'
    assert not planfile.exists() and not folder.exists()
    files=set(get_codes()+[HERE/'lock.json',HERE/'PIXELS.md',HERE/'controls_recovered.csv',HERE/'paired_injections.csv'])
    for u in json.loads((HERE/'lock.json').read_bytes())['files']:files.add((HERE/u).resolve())
    for g in groups:
        for f in (BASE/'reports'/('revisit_'+g)).glob('*.json'):files.add(f)
    if not training:
        files.update([HERE/'discovery_receipts.jsonl.gz',HERE/'signed_scans.zip',folder.parent.parent/(name+'_decisions.md')])
        receipts=entries()
        screens=set()
        for g in groups:screens.update(w['tic']for w in json.loads((BASE/'reports'/('revisit_'+g)/'early.json').read_bytes())['rows'])
        assert set(tics)<=screens
        for f in (BASE/'provenance/scix').glob('revisit_*.json'):files.add(f)
        for prior in BRANCH.glob('*/plan.json'):
            assert not set(tics)&set(json.loads(prior.read_bytes())['selection'])
    jobs=[];forecasts=[]
    for tic in tics:
        files.update([HERE/'fields'/f'{tic}.csv.gz',HERE/'fields'/f'{tic}.json'])
        targets=calibration(tic)if training else predictions(tic,files,receipts)
        st=[]
        for f in sorted((HERE/'prf').glob(f'{tic}_*.json')):
            j={**json.loads(f.read_bytes())['job'],'role':role};files.add(f);assert_job(j,role)
            assert all(not p.exists()for p in paths(j))
            jobs.append(j);st.append(j)
        if not training:assert set(j['sector']for j in st)==cut(x.set_index('tic').loc[tic].available)
        assert st
        for t in targets:
            draws=pd.read_csv(BASE/t['draws'])if t['draws']else None
            b,p=t['btjd'],t['period'];t['nominal_windows']=[]
            for j in st:
                m=j['midpoint']
                for n in range(math.ceil((m-17-b)/p),math.floor((m+17-b)/p)+1):
                    q=dict(sector=j['sector'],cycle=n,btjd=b+n*p)
                    if draws is not None:q['joint_quantiles']=np.quantile(draws.btjd+n*draws.period,[.025,.16,.5,.84,.975]).tolist()
                    t['nominal_windows'].append(q)
            forecasts.append(t)
    obj=dict(utc=stamp(),lock=LOCK,selection=tics,group=role,jobs=jobs,forecasts=forecasts,offset_divisions=N_SHIFT,
      files={str(f.relative_to(BASE)):dig(f)for f in sorted(files)})
    write_exact(planfile,canonical(obj));h=dig(planfile)
    write_exact(planfile.with_suffix('.sha256'),(h+'  plan.json\n').encode())
    validate(name,h)
    print(h,len(tics),len(jobs),len(files),len(forecasts),flush=True)
if __name__=='__main__':
    lock(sys.argv[1],list(map(int,sys.argv[3:])),sys.argv[2].split(',') if len(sys.argv)>2 else ())

