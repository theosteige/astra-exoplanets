"""Strictly offline disjoint K2 comparison test, with no target data accessor."""
import sys
sys.path.insert(0,'design/interlock/imports')
import json,io,gzip,shutil,traceback
from pathlib import Path
from functools import lru_cache
import numpy as np,pandas as pd
from repeat079_select import R,S,F,POSITIVES,EXCLUDE,TARGET,D,A,LOCK,MISSION,sha,stamp,blob,pin,sample,emit
from repeat079_model import process,inject,predict,fixed,align
from coherent_data import offline
REG=R/'registration.json'
SEAL=R/'seal.json'
PASSAGES='23db5bbc9bb1ab64b0a273bf6eacb2b9f0ce2b554e7fa49efe73fe9bfc666284'
ACTIVE=None
def capacity():
    if shutil.disk_usage('.').free<10*2**30+5*2**20:raise RuntimeError('disk floor')
def hashes(lock):
    assert __debug__ and sha(REG.read_bytes())==lock
    reg=json.loads(REG.read_bytes())
    assert json.loads(SEAL.read_bytes())['registration_sha256']==lock
    for p,h in reg['inputs'].items():assert sha(Path(p).read_bytes())==h,p
    return reg
@lru_cache(maxsize=1)
def catalog():
    assert sha((R/'passages.csv').read_bytes())==PASSAGES
    r=list(pd.read_csv(R/'passages.csv').itertuples())
    a={v.epic:v for v in r}
    assert len(a)==len(r)==37 and not set(a).intersection(EXCLUDE)
    assert {v.epic for v in r if v.role=='known'}==set(POSITIVES)
    return a
@lru_cache(maxsize=1)
def metadata():return json.loads(gzip.decompress((S/'receipts.json.gz').read_bytes()))
def checkrow(e,c,role):
    if not __debug__ or e in EXCLUDE or c!=18 or e not in catalog():raise ValueError('Excluded identity or campaign')
    row=catalog()[e]
    if row.role!=role or row.campaign!=c or row.TESS!='forbidden':raise ValueError('Excluded role')
    if sample()[e].train!=(5,18)or c in sample()[e].test:raise ValueError('Non-discovery cycle')
    if row.folder not in ('everest_light','everest2'):raise ValueError('Unexpected reduction')
    ft=A/row.folder/f'{e}_{c}.npz';sff=A/'train'/f'{e}_c{c}.txt.gz';mast=A/'pdc'/f'{e}_c{c}.npz'
    m=json.loads(metadata()[str(mast.with_suffix('.json'))])
    w=json.loads(metadata()[str(sff.with_suffix('.json'))])
    f=json.loads(metadata()[str(ft.with_suffix('.json'))])
    assert all(int(k['epic'])==e and k['camp']==18 for k in (m,w,f))
    assert m['npz']==row.SAP_packed and m['lock']==MISSION and m['sha256']==row.SAP and m['channel']==row.channel
    assert f['npz']==row.FCOR_packed and f['sha256']==row.FCOR
    assert w['sha256']==row.SFF and w['mode']=='train' and w['lock']==LOCK
    return ft,sff,mast
def exposure(e,c,role):
    ft,sff,mast=checkrow(e,c,role)
    if ACTIVE is None:raise RuntimeError('No comparison release')
    row=catalog()[e]
    def columns(file,expected,names):
        if file.is_symlink():raise ValueError('Unexpected link')
        b=file.read_bytes();assert sha(b)==expected
        with np.load(io.BytesIO(b),allow_pickle=False)as q:return [np.asarray(q[n],float)for n in names]
    t,y,f=columns(ft,row.FCOR_packed,['t','f','q'])
    u,z=columns(mast,row.SAP_packed,['TIME','SAP_QUALITY'])
    assert not sff.is_symlink()
    b=gzip.decompress(sff.read_bytes());assert sha(b)==row.SFF
    return align(e,t,y,f,b,u,z)
def perform(r,exp,planets):
    e=r.epic
    info=dict(epic=e,role=r.role,mag=r.mag,channel=r.channel,matched=r.matched)
    a=exposure(e,18,r.role)
    if a is None:raise RuntimeError('Fewer than 350 paired cadences')
    s=process(a)
    outcome=dict(**info,n_fc=a.n_fc,n_sff=a.n_sff,n_mission=a.n_mission,n=len(a.t),start=a.t[0],end=a.t[-1],
        sigma=s['full'].sig,rho=s['full'].rho,fc_scale=s['fc'].sig,ss_scale=s['ss'].sig)
    tests=[]
    if r.role=='known':
        for v in planets[planets.epic==e].itertuples():
            for w in fixed(s,v.pl_orbper,v.pl_tranmid-2454833.,v.pl_trandur/24.):
                tests.append(dict(**info,kind='known',name=v.pl_name,**w))
        return outcome,tests
    for m in predict(s,aliases=True):
        tests.append(dict(**info,kind='null',**m))
    for v in exp[exp.epic==e].itertuples():
        new=inject(a,v)
        m,=predict(process(new),signs=(v.sign,))
        true=v.epoch+52*v.period
        dt=m['middle']-true
        ok=abs(dt)<=.5*v.duration
        tests.append(dict(**info,rep=v.rep,kind=v.kind,true_d=v.duration,true_depth=v.depth,true_middle=true,dt=dt,
            aligned=ok,success=bool(m['qualify']and ok),**m))
    return outcome,tests
def serial(x):
    # Persistent per-star results. No compressed flux arrays are serialized.
    def one(v):
        if isinstance(v,dict):return {k:one(j)for k,j in v.items()}
        if isinstance(v,(tuple,list)):return [one(j)for j in v]
        if isinstance(v,np.generic):return one(v.item())
        if isinstance(v,float)and not np.isfinite(v):return str(v)
        return v
    return blob(one(x))
def decision(known,noise,inj,inventory,failed):
    result=[];checks={}
    complete=len(inventory)==37 and len(known)==6 and len(noise)==70 and len(inj)==420 and not failed
    checks['complete']=complete
    if complete:
        z=known[known.sign==1]
        checks['known']=bool(z.success.sum()>=2 and z[z.pl_name=='K2-124 b'].success.all()and not known[known.sign==-1].success.any())
        checks['quiet_nulls']=not bool(noise.qualify.any())
        checks['coverage']=bool(noise[noise.matched & noise.sign.eq(1)].p_coverage.ge(.45).sum()>=12)
        for group in ('both','strict','same_role'):
            for close in (True,False):
                q=inj if group=='both'else inj[inj.role==group]
                if close:q=q[q.matched]
                for kind in ('core','attenuated','impulse'):
                    for sg in (1,-1):
                        v=q[(q.kind==kind)&(q.sign==sg)]
                        result.append(dict(group=group,matched_only=close,kind=kind,sign=sg,n=len(v),
                            stars=v.epic.nunique(),positive=int(v.qualify.sum()),recovered=int(v.success.sum()),
                            one_or_more=int(v.groupby('epic').success.max().sum()),fraction=float(v.success.mean())))
        q=inj[inj.matched]
        for sg in (1,-1):
            z=q[(q.sign==sg)&q.kind.eq('core')]
            n=inj[inj.sign.eq(sg)&inj.kind.eq('core')]
            imp=inj[inj.sign.eq(sg)&inj.kind.eq('impulse')]
            assert len(z)==32 and len(n)==70 and len(imp)==70
            checks[f'core_{sg}']=bool(z.success.sum()>=4 and z.groupby('epic').success.max().sum()>=3
               and z[z.role=='strict'].success.sum()>=1 and z[z.role=='same_role'].success.sum()>=1)
            checks[f'impulse_{sg}']=bool(imp.qualify.sum()<=3 and imp.qualify.sum()<n.success.sum())
        z=q[q.kind.eq('core')]
        checks['direction_stability']=bool(abs(int(z[z.sign==1].success.sum())-int(z[z.sign==-1].success.sum()))<=8)
    return dict(checks=checks,passed=bool(all(checks.values())),comparison_only=True,target_release=False,
        n_completed=len(inventory),n_failed=len(failed)),pd.DataFrame(result)
def run(lock,remote,when):
    global ACTIVE
    if not __debug__:raise RuntimeError('Use assertions')
    sys.addaudithook(offline)
    reg=hashes(lock);capacity()
    assert reg['utc']<=when<stamp()and len(remote)==40 and set(remote)<=set('0123456789abcdef')
    auth=F/'authorization.json'
    if not auth.exists():pin(auth,blob(dict(utc=stamp(),registered=lock,remote=remote,when=when,access='37 comparisons only')))
    a=json.loads(auth.read_bytes())
    assert a['registered']==lock and a['remote']==remote and a['when']==when
    ACTIVE=lock
    exp=pd.read_csv(R/'experiments.csv');planets=pd.read_csv(D/'fill_track/known.csv')
    inventory=[];failed=[];trials=[]
    for e,r in catalog().items():
        capacity()
        p=F/'runs'/f'{e}.json.gz'
        if not p.exists():
            start=stamp()
            try:
                data,tests=perform(r,exp,planets)
                doc=dict(inventory=data,tests=tests,ok=True)
            except Exception as exc:
                doc=dict(error=type(exc).__name__,detail=str(exc)[:100],ok=False,lines=[(Path(v.filename).name,v.lineno)for v in traceback.extract_tb(exc.__traceback__)])
            doc.update(epic=e,role=r.role,start=start,end=stamp(),registration=lock)
            capacity();pin(p,gzip.compress(serial(doc),mtime=0))
        res=json.loads(gzip.decompress(p.read_bytes()))
        assert res['registration']==lock and res['epic']==e and a['utc']<=res['start']<=res['end']
        if res['ok']:
            inventory.append(res['inventory']);trials.extend(res['tests'])
        else:failed.append(res)
        print(e,r.role,'recorded'if res['ok']else 'failed',flush=True)
    known=pd.DataFrame([v for v in trials if v['kind']=='known']).rename(columns={'name':'pl_name'})
    noise=pd.DataFrame([v for v in trials if v['kind']=='null'])
    inj=pd.DataFrame([v for v in trials if v['kind']not in ('null','known')])
    d,u=decision(known,noise,inj,inventory,failed)
    for key,v in [('known',known),('nulls',noise),('injections',inj),('inventory',pd.DataFrame(inventory)),('counts',u)]:
        emit(F/(key+'.csv.gz'),v)
    pin(F/'failures.json',serial(failed));pin(F/'decision.json',serial(d));print(d)
if __name__=='__main__':
    if len(sys.argv)!=5 or sys.argv[1]!='--controls':raise RuntimeError('Use --controls DIGEST COMMIT UTC')
    run(*sys.argv[2:])
