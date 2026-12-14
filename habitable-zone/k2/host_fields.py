"""Catalog-only contamination audit for the 838 eligible K2 directions."""
import io,json,gzip,sys,hashlib
from pathlib import Path
from math import sin,cos
import numpy as np
import pandas as pd
from acquire import session,stamp,sha
from host_inventory import DEST,pin

URL='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
SOURCES={
 'wise':('II/328/allwise','AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,ccf,qph,ex'),
 'gaia':('I/355/gaiadr3','Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,e_pmRA,e_pmDE,Gmag,BP-RP,RPmag,RUWE,IPDfmp')
}
RADIUS=66
STEP=82
OUT=DEST/'fields'


def roster():
    x=pd.read_csv(DEST/'census.csv.gz',dtype={'epic':str,'tid':str,'Gaia':str})
    x=x[x.possible].reset_index(drop=True)
    if len(x)!=838:raise ValueError('Unexpected host list')
    return x


def body(key,x):
    rows=[f'{r.ra:.8f}{r.dec:+.8f}'for r in x.itertuples()]
    table,columns=SOURCES[key]
    fields=['-source='+table,'-out.max=50000','-out='+columns,'-out.add=_q,_r',
            f'-c.rs={RADIUS}','-out.meta=huD','-out.form=mini','-oc.form=d',
            '-c=<<====Targets',*rows,'====Targets']
    return '\n'.join(fields).encode()


def parse(data,n):
    lines=[z for z in data.decode('utf-8','replace').splitlines()if not z.startswith('#') and z.strip()]
    if not lines or not lines[0].startswith('_q\t_r\t'):
        raise ValueError('No list response '+str(lines[:1])[:140])
    clean='\n'.join([lines[0]]+lines[3:])+'\n'
    x=pd.read_csv(io.StringIO(clean),sep='\t',dtype=str,keep_default_na=False)
    for c in x:x[c]=x[c].str.strip()
    for c in x:
        if c not in ['Source','AllWISE','ccf','qph']:x[c]=pd.to_numeric(x[c],errors='coerce')
    if not x._q.between(1,n).all()or not x._r.between(0.,RADIUS+.1).all()or len(x)>=49999:
        raise ValueError('Unexpected list index, radius or truncation')
    return x,clean.encode()


def group(key,i,x,online=False):
    payload=body(key,x)
    p=OUT/f'{key}_{i:04}.tsv.gz';meta=p.with_suffix('.json')
    if p.exists()and meta.exists():
        q=json.loads(meta.read_bytes())
        assert q['body']==sha(payload)and q['stored']==sha(p.read_bytes())
        b=gzip.decompress(p.read_bytes()).decode()
        z=b.splitlines()
        data=('\n'.join([z[0],'units','separator',*z[1:]])+'\n').encode()
        y,_=parse(data,len(x))
    elif online:
        with session().post(URL,data=payload,timeout=(10,80))as r:
            r.raise_for_status();raw=r.content
        y,clean=parse(raw,len(x))
        if len(y)<.5*len(x):raise ValueError('Too few catalog rows')
        if not all(a in y for a in SOURCES[key][1].split(',')):raise ValueError(list(y))
        b=gzip.compress(clean,mtime=0)
        q=dict(utc=stamp(),url=URL,catalog=SOURCES[key][0],rows=len(y),n=len(x),body=sha(payload),
               received_sha256=sha(raw),stored=sha(b),nonempty=int(y._q.nunique()))
        pin(p,b);pin(meta,(json.dumps(q,indent=2)+'\n').encode())
    else:raise FileNotFoundError(str(p))
    y.insert(0,'epic',x.epic.to_numpy()[y._q.astype(int).to_numpy()-1])
    return y


def survey(online=False):
    OUT.mkdir(parents=True,exist_ok=True)
    x=roster()
    for key in ('wise',):
        for i in range(0,len(x),STEP):
            y=group(key,i,x.iloc[i:i+STEP],online)
            print(key,i,len(y),y.epic.nunique(),flush=True)


if __name__=='__main__':survey('--retrieve'in sys.argv)
