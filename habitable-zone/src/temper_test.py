"""New Kepler experiment, sharing the earlier immutable posterior scorer."""
from temper_discovery import *
from temper_design import stamp
import temper_review as rev
import kepler_test as kt
import kepler_review as kr
from types import SimpleNamespace
from pathlib import Path
SRC=TOP/'src'
def write(path,x):
    body=(json.dumps(x,indent=2,allow_nan=False)+'\n').encode()
    if path.exists():assert path.read_bytes()==body,str(path)
    else:save(path,body)
def sample(r,v,source,sg,rk,check=False):
    k=r.KIC
    folder=source/str(k)/('dip' if sg==1 else 'bright')
    folder.mkdir(exist_ok=True,parents=True)
    data=recover(r,v,False)
    d=read(k)
    assert d['lock']==hashf(C/'allocation.json')
    assert all(m['utc']>v['utc']for m in d['records'])
    dest=source/str(k)/receipt(k).name
    if dest.exists():assert hashf(dest)==hashf(receipt(k))
    else:save(dest,receipt(k).read_bytes())
    pool=[s for s in d['scans'] if s['sign']==sg and s['rank']==rk]
    if not pool:return
    u=SimpleNamespace(**pool[0])
    kr.known=known
    curves=kr.lightcurves(r,data)
    ev=kr.events(kr.spec(curves),u.P,u.T,u.D*1.12)
    seed=kr.clock(u)
    info=dict(kic=k,clock=seed,source_sha={int(m['QUARTER']):m['sha256']for m,*_ in data},
            discovery=hashf(dest),previous=kr.prior_match(k,ev,u.D),masked=known(k))
    write(folder/'input.json',info)
    pd.DataFrame(ev).to_csv(folder/'events.csv',index=False,float_format='%.13g')
    primary=None
    for name,lab,deg,short,power in [('primary','p',1,False,16),('sap','s',1,False,13),('short','p',2,True,13)]:
        sl=kr.slots(curves,seed,lab,deg,short)
        m,draws=kr.fit(seed,sl,k,power)
        if not m:continue
        write(folder/(name+'.json'),m)
        if name=='primary':
            b=folder/'draws.csv.gz'
            draws.to_csv(b,index=False,compression=dict(method='gzip',mtime=0))
            primary=dict(tag='dip'if sg==1 else 'bright',sign=sg,**{key:a[2]for key,a in m['summary'].items()},
                         draws=b.relative_to(TOP).as_posix(),mask_koi=True)
            assert primary['depth_ppm']*sg>0 and not set(info['source_sha'])&set(map(int,r.test.split()))
            print(k,sg,'ESS',round(m['ess'],2),'lnLR',round(m['local_log_mean_ratio'],2),'P',round(primary['period'],6),
               round(primary['hours'],3),'depth',round(primary['depth_ppm'],2),flush=True)
    return primary
def fit(name,controls):
    folder=C/name
    assert not(folder/'prospective.json').exists()
    x,v=verify_plan();mask_setup()
    stars={r.KIC:r for r in x.itertuples(index=False)}
    tab=pd.read_csv(folder/'selection.csv')
    assert tab.KIC.is_unique and not tab.control.any()
    selected=[(int(u.KIC),u.rank)for u in tab.itertuples()]
    if controls:
        p=Path('temper_review/bench.csv')
        d=pd.read_csv(p)
        assert set(d.KIC)==set(v['control_hosts'])
        save(folder/'control_recovery.csv',p.read_bytes())
        for u in d[(d.kind=='CONFIRMED')&(d.nominal_test>0)].itertuples(index=False):
            selected.append((int(u.KIC),max(1,int(u.rank))))
    runs=[]
    for k,rk in selected:
        r=stars[k]
        tests=[]
        for sg,j in [(1,rk),(-1,1)]:
            task=sample(r,v,folder,sg,j)
            if task:tests.append(task)
        if r.control:
            for u in catalogue()[k]:
                if u.benchmark:
                    tests.append(dict(tag=u.kepler_name,sign=1,btjd=u.koi_time0bk,period=u.koi_period,
                                 hours=u.koi_duration,depth_ppm=u.koi_depth,draws=None,mask_koi=True))
        assert tests
        runs.append(dict(KIC=k,train=list(map(int,r.train.split())),test=list(map(int,r.test.split())),
                   benchmark=r.control,trials=tests))
    write(folder/'forecasts.json',runs)
def freeze(name):
    x,v=verify_plan()
    folder=C/name;p=folder/'prospective.json'
    assert not p.exists()and not p.with_suffix('.sha256').exists()
    t=json.loads((folder/'forecasts.json').read_bytes())
    previous={k['KIC']for f in C.glob('*/prospective.json')for k in json.loads(f.read_bytes())['targets']}
    ks={k['KIC']for k in t}
    assert len(ks)==len(t)and not ks&previous
    assert not any((Path('temper_reserved')/str(k)).exists() for k in ks)
    assert (folder/'identities.json').exists() and (folder/'literature_subset.json').exists()
    files=[p0 for p0 in folder.rglob('*')if p0.is_file()]
    files.extend([C/'allocation.json',C/'allocation.sha256',C/'test.md',TOP/'reports'/('temper_'+name)/'catalogue_check.json'])
    files.extend([SRC/(s+'.py')for s in kt.SOURCES+['cut_train','temper_test','temper_design','temper_discovery','temper_review','temper_prior']])
    files.extend([SRC/'sequences.cpp',*[C/n for n in v['files']]])
    for r in t:
        if not r['benchmark']:assert {y['sign']for y in r['trials']}=={1,-1}
    freeze=dict(utc=stamp(),times='BKJD = BJD_TDB - 2454833. The btjd key is a generic day field.',
        files={f.relative_to(TOP).as_posix():hashf(f)for f in sorted(set(files))},targets=t)
    write(p,freeze)
    p.with_suffix('.sha256').write_text(hashf(p)+'  prospective.json\n')
    print(hashf(p),freeze['utc'],len(t),len(freeze['files']),sum(len(q['test'])for q in t))
def wire():
    mask_setup();kr.known=known
    kt.LAB=C;kt.verify=verify_plan;kt.SEALED=Path('temper_reserved')
def run(name):
    wire()
    # Only the existing scorer can open the assigned reserve. It checks all digests.
    kt.test(name)
    d=C/name/'blind'
    z=pd.read_csv(d/'scores.csv')
    if 'p_z'not in z:return
    z['single_strong']=(z.p_n==1)&(z.p_z>=5.8)&(z.s_z>=4.)&(z.p_marginal>=9.)&(z.null_count>=100)&(z.p_phase<=.01)&(z.p_invert<=.01)
    z.to_csv(d/'review.csv',index=False)
    print('passes',sum(z.passes.eq(True)),'single',sum(z.single_strong))
if __name__=='__main__':
    op,n=sys.argv[1:3]
    if op=='fit':fit(n,'--controls'in sys.argv)
    if op=='freeze':freeze(n);wire();kt.validate(n)
    if op=='verify':wire();kt.validate(n)
    if op=='test':run(n)

