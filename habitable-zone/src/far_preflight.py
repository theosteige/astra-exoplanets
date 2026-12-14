"""Static catalog screen for outer-field TESS stars, before photometric assignment."""
import json,sys,datetime as dt,time,hashlib,shutil,os
from pathlib import Path
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from far_catalog import ROOT,WORK,dig
import public_records as pr
import candidate_catalog as cc
import yield_ffi as yf
D=ROOT/'far1'
def put(p,b):
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():assert p.read_bytes()==b,p
    else:p.write_bytes(b)
def save(p,x):
    put(p,x.to_csv(index=False,float_format='%.15g').encode())
def select():
    p=WORK/'joined321.parquet';f=pd.read_parquet(p)
    x=f[f.ok&f.clear&(f.ts<=3900)&(f.rad<=.55)&(f.leak<.16)&(f.z1>=.97)].sort_values('z1',ascending=False).reset_index(drop=True)
    assert x.tic.is_unique and x.source_id.is_unique and x.guard.min()>315 and x.dr3.eq(x.source_id).all()
    assert x.source_id.str.fullmatch('[0-9]+').all()
    x['self_sep']=np.inf
    reject=set()
    for yr in [0.,5.,11.]:
        a=yf.offsets(x,'ra16','dec16',yr)
        tr=cKDTree(a)
        dist=tr.query(a,k=2)[0][:,1]
        x['self_sep']=np.minimum(x.self_sep,2*np.arcsin(dist/2.)*206264.806)
        for l,r in tr.query_pairs(320./206264.806):reject.add(max(l,r))
    x['pair_veto']=x.index.isin(reject)
    x.insert(0,'order',np.arange(len(x))+1)
    frames=[]
    for n in [1,2,3]:
        a=pd.read_parquet(WORK/f'visits{n}.parquet')
        frames.append(a[a.tic.isin(x.tic)])
    visits=pd.concat(frames).sort_values(['tic','sector'])
    assert not visits.duplicated(['tic','sector']).any() and len(visits)==x.nv.sum()
    assert visits.two.sum()==x.n.sum()
    save(D/'stars.csv',x)
    x=x.set_index('tic')
    save(D/'geometry.csv',visits)
    sources=[p,WORK/'grd321.json',*(WORK/(tag+str(n)+suffix)for n in [1,2,3] for tag,suffix in
                  [('tic','.json'),('gaia','.json'),('screen','.json'),('tic','.parquet'),('neighbors','.parquet'),('power','.parquet'),('visits','.parquet')])]
    info={str(s):dig(s)for s in sources}
    info.update({f.name:dig(f)for f in [D/'stars.csv',D/'geometry.csv']})
    put(D/'generation.json',(json.dumps(info,indent=1)+'\n').encode())
    print(len(x),len(visits),x.n.sum(),x.pair_veto.sum(),x.self_sep.min(),flush=True)
def fetch():
    x,d=cc.load('far1')
    assert d==D and dig(d/'stars.csv')==json.loads((d/'generation.json').read_text())['stars.csv']
    tags=[]
    for k,tic in enumerate(x.tic):
        a=time.monotonic()
        if shutil.disk_usage('.').free<10*2**30:raise RuntimeError('free disk')
        p=pr.R/str(tic)/'exofop.json'
        u='https://exofop.ipac.caltech.edu/tess/target.php?id='+str(tic)+'&json'
        existing=p.exists()
        b=pr.fetch(p,u)
        if not b:tags.append(tic)
        elif isinstance(json.loads(b),dict):
            assert json.loads(p.with_suffix('.json.meta').read_text())['sha256']==hashlib.sha256(b).hexdigest()
        else:raise ValueError('nonobject')
        if k%10==0:print(k,len(x),len(tags),flush=True)
        if len(tags)>=3 and set(x.tic.iloc[k-2:k+1]).issubset(tags):raise RuntimeError('service unavailable')
        if not existing:time.sleep(max(.1,1.65-(time.monotonic()-a)))
    cc.summarize(x,d)
    print('missing',list(map(int,tags)))
if __name__=='__main__':
    assert __debug__
    {'select':select,'fetch':fetch}[sys.argv[1]]()
