"""Pre-observation split for the non-local short cadence list."""
from pathlib import Path
from datetime import datetime,timezone
import sys,json,hashlib
import numpy as np,pandas as pd
TOP=Path(__file__).resolve().parents[1]
D=TOP/'far/far1'
W=Path('far_work/observations')
LOCK=D/'allocated.json'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def put(p,b):
    if p.exists():assert p.read_bytes()==b,p
    else:p.write_bytes(b)
def now():return datetime.now(timezone.utc).isoformat()
def fixed(x):
    return (json.dumps(x,indent=1,allow_nan=False,sort_keys=True)+'\n').encode()
def split():
    x=pd.read_csv(D/'stars.csv',dtype={'source_id':str,'dr3':str})
    v=pd.read_csv(D/'geometry.csv')
    prior=json.loads((D/'catalogue.json').read_bytes())
    ex=json.loads((D/'fop.json').read_bytes())
    assert set(x.tic)==set(v.tic)=={z['tic'] for z in ex}
    assert len(x)==len(ex)==prior['checks']==204
    assert (x.guard>315).all() and not x.pair_veto.any() and x.self_sep.min()>400
    assert not x.known.any() and not v.duplicated(['tic','sector']).any()
    assert all(z['archives']['exofop.json']['status']==200 and not z['planet_names'] for z in ex)
    assert all('Robo-AO' in item['fdesc'] and item['ftype']=='Image' for z in ex for item in z['files'])
    bad=set(a['tic']for a in prior['hits'])
    x['prior_exclude']=x.tic.isin(bad)
    v=v.merge(x[['tic','tmag','order']]).sort_values(['order','sector']).reset_index(drop=True)
    v['basis']=v['info'].where(v.two|(v.tmag<13.50)|(v.sector<=55),.24)
    v['role']='closed'
    for tid,z in v.groupby('tic',sort=False):
        if tid in bad:
            v.loc[z.index,'role']='blocked'
            continue
        trial=np.arange(5,len(z)-3)
        pref=np.cumsum(z.basis.to_numpy())
        n=trial[np.argmin(abs(pref[trial-1]/pref[-1]-.69))]
        v.loc[z.index[:n],'role']='early'
    return x,v
def verify(proof=None):
    h=sha(LOCK)
    assert proof is None or proof==h
    assert h==LOCK.with_suffix('.sha256').read_text().split()[0]
    z=json.loads(LOCK.read_bytes())
    for f,g in z['inputs'].items():assert sha(TOP/f)==g,f
    x,v=split()
    assert sha(D/'roles.csv')==hashlib.sha256(v.to_csv(index=False).encode()).hexdigest()
    assert v.shape[0]==7574 and v[(v.role=='early')&v.tic.isin(x[x.prior_exclude].tic)].empty
    a=x[~x.prior_exclude].copy()
    assert v.query("role=='early'").groupby('tic').size().min()>=5
    assert v.query("role=='closed'").groupby('tic').size().min()>=4
    assert set(a.tic)==set(v[v.role=='early'].tic)==set(v[v.role=='closed'].tic)
    return a,v
def register():
    assert not LOCK.exists()
    x,v=split()
    put(D/'roles.csv',v.to_csv(index=False).encode())
    files=[D/n for n in ['PLAN.md','stars.csv','geometry.csv','generation.json','fop.json','catalogue.json','roles.csv']]
    files+=[TOP/'src'/(m+'.py')for m in ['far_catalog','far_screen','far_gaia','far_join','far_preflight','far_plan','far_data','hybrid_ffi','get_lc','mixed_search','whiten','candidate_catalog']]
    conf=dict(utc=now(),inputs={str(p.relative_to(TOP)):sha(p)for p in files},excluded=x[x.prior_exclude].tic.tolist(),
          eligible=int((~x.prior_exclude).sum()),counts=v.role.value_counts().to_dict(),access='early only')
    put(LOCK,fixed(conf))
    put(LOCK.with_suffix('.sha256'),(sha(LOCK)+'  allocated.json\n').encode())
    print(sha(LOCK),verify()[1].role.value_counts())
if __name__=='__main__':
    assert __debug__
    if sys.argv[1]=='register':register()
    elif sys.argv[1]=='verify':print(sha(LOCK),len(verify()[0]))
    else:raise ValueError(sys.argv[1])
