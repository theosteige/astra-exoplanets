"""Frozen test of LP 585-58 and seven public ephemerides on complete reserved sectors."""
from local_clock import *
from recovery import ACTUAL
from profile_events import extract,measure
from scipy.stats import median_abs_deviation
ROOT=REPORT.parent;R=REPORT/'round1';TEST=R/'reserved';TC=212961494
PL=TEST/'plan.json'
DEPTHS={52005579:1215.,271971130:4774.,150428135:613.,420112589:3396.,235678745:951.,44898913:6659.,198485881:4525.}
def write_plan():
    if PL.exists():raise FileExistsError(PL)
    TEST.mkdir(exist_ok=True,parents=True)
    main=json.loads((R/str(TC)/'primary.json').read_text())
    clocks={k:float(v[2])for k,v in main['summary'].items()}
    trial=next(t for t in json.loads((R/'triggers.json').read_bytes())['trials']if t['tic']==TC)
    sample=pd.read_csv(OUT/'stars.csv',dtype={'reserve':str}).fillna({'reserve':''})
    vis=pd.read_csv(OUT/'visits.csv.gz')
    obs=[]
    def one(tic,tag,b,p,h,ing,dep,ss):
        live=sample[sample.tic==tic].iloc[0]
        assert set(ss).issubset(set(map(int,live.reserve.split())))
        sub=vis[(vis.tic==tic)&(vis.sector.isin(ss))]
        assert sub.reserved.all() and len(sub)==len(ss)
        obs.append(dict(tic=tic,tag=tag,btjd=b,period=p,hours=h,ingress=ing,depth_ppm=dep,visits={int(q.sector):q.file for q in sub.itertuples()}))
    one(TC,'science',clocks['btjd'],clocks['period'],clocks['hours'],clocks['ingress'],clocks['depth_ppm'],[43])
    anti=trial['bright'];one(TC,'bright',anti['btjd'],anti['period'],anti['hours'],.14,-anti['depth_ppm'],[43])
    for t,(name,p,b,h)in ACTUAL.items():
        sec=list(map(int,sample.loc[sample.tic==t,'reserve'].iloc[0].split()))
        one(t,name,b,p,h,.14,DEPTHS[t],sec[:2])
    files=[R/'triggers.json',R/str(TC)/'primary.json',R/str(TC)/'draws.csv',R/'catalogue_check.json',TEST/'protocol.md',ROOT/'survey'/'visits.csv.gz',ROOT/'survey'/'stars.csv']
    files+=[ROOT/'src'/k for k in ['confirm_one.py','recovery.py','get_lc.py','local_clock.py','find.py','profile_events.py']]
    plan=dict(utc=stamp(),files={str(k.relative_to(ROOT)):sha(k) for k in files},source=TC,clocks=obs,baseline='discovery sectors 42 and 70',offsets=512)
    PL.write_text(json.dumps(plan,indent=2)+'\n')
    PL.with_suffix('.sha256').write_text(sha(PL)+'  plan.json\n')
    print(sha(PL),plan['utc'],len(obs),flush=True)
def verify():
    if sha(PL)!=PL.with_suffix('.sha256').read_text().split()[0]:raise ValueError('digest')
    x=json.loads(PL.read_text())
    for k,v in x['files'].items():
        if sha(ROOT/k)!=v:raise ValueError('file changed '+k)
    return x
def download():
    x=verify()
    folder=Path('reserved')/'LP585';folder.mkdir(exist_ok=True,parents=True)
    seen={}
    for clock in x['clocks']:
        t=clock['tic']
        for n,file in clock['visits'].items():
            n=int(n);key=f'{t}_{n}';loc=folder/(key+'.npz')
            if key in seen:continue
            if loc.exists():
                h=json.loads(loc.with_suffix('.json').read_text())
                assert h['lock']==sha(PL) and h['bundle']==sha(loc)and h['filename']==file
            else:
                t0=stamp();assert t0>x['utc']
                a,h=read(t,n,file,extra=('PDCSAP_FLUX_ERR','SAP_FLUX_ERR'))
                b=io.BytesIO();np.savez_compressed(b,**a)
                save(loc,b.getvalue())
                h.update(lock=sha(PL),utc=t0,bundle=sha(loc))
                loc.with_suffix('.json').write_text(json.dumps(h,indent=2)+'\n')
            seen[key]=h;print(key,h['TSTART'],h['TSTOP'],h['sha256'],flush=True)
    (TEST/'downloads.json').write_text(json.dumps(seen,indent=2)+'\n')
def epochs(clock,seen):
    t=clock['tic']
    for sec in clock['visits']:
        key=f'{t}_{sec}'
        h=seen[key];loc=Path('reserved')/'LP585'/(key+'.npz')
        assert sha(loc)==h['bundle']and h['lock']==sha(PL)
        with np.load(loc)as data:
            arr=reduce(data)
        yield h,arr[:,0],arr[:,1],arr[:,2],arr[:,3]
def measured(data,clock,phase=0.,which='pdc'):
    p,b,dh=[clock[k]for k in ['period','btjd','hours']]
    dep=clock['depth_ppm'];sg=np.sign(dep)
    rows=extract(data,p,b+phase*p,dh/24.,channels=(which,))
    z=measure(rows,which,sg)
    if not z:return None,[]
    stat=dict(n=len(rows),weight=z['err']**-2,depth=z['depth']*sg,error=z['err'],z=z['z'],drop=z['drop'],chi=z['chi'],expected=abs(dep)/z['err'],fixed_ll=(abs(dep)*z['depth']-.5*dep*dep)/z['err']**2)
    return stat,rows
def compare():
    x=verify();seen=json.loads((TEST/'downloads.json').read_text())
    stats=[];vis=[];controls=[]
    for clock in x['clocks']:
        tic=clock['tic'];tag=clock['tag']
        data=list(epochs(clock,seen))
        v,rows=measured(data,clock);a,sap=measured(data,clock,which='sap')
        if not v:
            stats.append(dict(tic=tic,tag=tag,n=0,passed=False));print(tag,'no coverage',flush=True);continue
        for u in rows+sap:vis.append(dict(tic=tic,tag=tag,**u))
        z=[]
        for j in range(1,x['offsets']+1):
            phase=j/(x['offsets']+1.)
            if min(phase,1-phase)*clock['period']<2.*clock['hours']/24.:continue
            o,_=measured(data,clock,phase)
            if not o:continue
            include=.44<=o['weight']/v['weight']<=2.3
            if include:z.append(o['z'])
            controls.append(dict(tic=tic,tag=tag,phase=phase,include=include,**o))
        width=max(1.,mad(np.asarray(z))) if len(z)>4 else 10.
        rank=float((1+np.sum(np.array(z)>=v['z']))/(len(z)+1.))
        adjusted=v['z']/width
        passed=bool(adjusted>=5 and rank<=.01 and v['fixed_ll']>=7. and len(z)>=100)
        s=dict(tic=tic,tag=tag,**v,alternate_z=a['z'] if a else None,n_phases=len(z),offphase_width=width,rank=rank,z_corr=adjusted,passed=passed)
        stats.append(s)
        print(tag,'n',s['n'],'depth',round(s['depth']),round(s['error']),'z',round(v['z'],3),'adj',round(adjusted,3),'rank',round(rank,4),passed,flush=True)
    pd.DataFrame(stats).to_csv(TEST/'scores.csv',index=False)
    pd.DataFrame(vis).to_csv(TEST/'events.csv',index=False)
    pd.DataFrame(controls).to_csv(TEST/'control_phases.csv',index=False)
def consistency():
    x=verify();seen=json.loads((TEST/'downloads.json').read_text())
    cl=x['clocks'][0];assert cl['tag']=='science'
    draws=pd.read_csv(R/str(TC)/'draws.csv').to_numpy()
    point=np.array([[cl[c]for c in ['btjd','period','hours','ingress','depth_ppm']]])
    final=[]
    for ch in ['PDCSAP_FLUX','SAP_FLUX']:
        ls=np.zeros(len(draws));nom=0;info=[]
        for sec in cl['visits']:
            key=f'{TC}_{sec}';h=seen[key];loc=Path('reserved')/'LP585'/(key+'.npz');assert sha(loc)==h['bundle']and h['lock']==sha(PL)
            with np.load(loc)as f:
                t=f['TIME'];y=f[ch];e=f[ch+'_ERR'];q=f['QUALITY']
            g=(q==0)&np.isfinite(t)&np.isfinite(y)&np.isfinite(e)
            b=cl['btjd'];p=cl['period'];tau=cl['hours']/24.
            for j in range(int(np.ceil((min(t[g])-b-tau*.55)/p)),int(np.floor((max(t[g])-b+tau*.55)/p))+1):
                c=b+j*p;keep=g&(abs(t-c)<tau*3.25)
                m=blocks(t[keep],y[keep].astype(float),e[keep].astype(float),np.ones(sum(keep)),c,tau,h['TIMEDEL'])
                if not m:continue
                m.update(tc=c,cycle=j)
                v=loglike(draws,m);v0=loglike(point,m)[0]
                ls+=v;nom+=v0
                info.append(dict(sec=int(sec),tc=c,coverage=m['coverage'],fixed=float(v0),marg=float(logsumexp(v)-np.log(len(v)))))
        final.append(dict(channel=ch,visits=info,fixed=float(nom),joint=float(logsumexp(ls)-np.log(len(ls)))))
    (TEST/'posterior_test.json').write_text(json.dumps(final,indent=2)+'\n');print(final,flush=True)
if __name__=='__main__':
    for mode in sys.argv[1:]:
        if mode not in ['write_plan','verify','download','compare','consistency']:raise ValueError(mode)
        globals()[mode]()
