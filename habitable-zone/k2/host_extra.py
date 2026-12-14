"""Check C3/C12/C19 manifest-only matches against GO metadata, never time series."""
import csv,io,gzip,sys,json
import numpy as np
import pandas as pd
from host_metadata import manifest,DEST,pin,store
from acquire import session,sha,stamp


def load(c):
    u=f'https://keplergo.github.io/KeplerScienceWebsite/data/campaigns/c{c}/K2Campaign{c}targets.csv'
    with session().get(u,timeout=(8,32))as r:
        r.raise_for_status()
        b=r.content
    return pd.read_csv(io.BytesIO(b),dtype=str,skipinitialspace=True),dict(campaign=c,url=u,sha256=sha(b),size=len(b))


def run():
    x=manifest()
    full=x['c19']&(x['sff3']|x['sff12'])
    pairs=pd.read_csv(DEST/'c19_index.csv.gz',dtype={'epic':str})
    lacking=full-set(pairs.epic)
    assert len(lacking)==473 and all('251455479'<=k<='251456953'for k in lacking)
    docs=[];q={}
    for c in (12,19):
        v,d=load(c);docs.append(d)
        v.columns=['epic','ra','dec','kp','programs']
        a=v[v.epic.isin(lacking)].copy()
        assert a.epic.is_unique and set(a.epic)==lacking
        q[c]=a
    z=q[19].merge(q[12],on='epic',suffixes=('','_12'),validate='one_to_one')
    assert z.ra_12.isna().all()and z.dec_12.isna().all()
    z['kp']=z.kp.astype(float)
    store('c19_supplement',z)
    pin(DEST/'supplement.json',(json.dumps(docs,indent=2)+'\n').encode())
    print(z[['kp']].describe(),flush=True)
    print(z.programs.value_counts().head(6),flush=True)


if __name__=='__main__':run()
