"""Discovery-only inputs and clock conventions for the EPIC 211718187 check."""
from pathlib import Path
from functools import lru_cache
import csv
import gzip
import json
import math
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from coherent_stress import SEAL,authorize,roster
from coherent_data import original,scale,expected
from search import CAD,phase,mad
from acquire import D,sha,sample
from nearby_catalog import pin
import pdc
import optics_fetch
from precision_stress import fit,aggregate
from joint import shape

ROOT=Path('findings/coherent')
CASE=ROOT/'211718187'
E=211718187
MASK=1130799|2048|8192
CH=24


def emit(stem,rows,compact=False):
    CASE.mkdir(parents=True,exist_ok=True)
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.13g',lineterminator='\n').encode()
    if compact:pin(CASE/(stem+'.csv.gz'),gzip.compress(b,compresslevel=6,mtime=0))
    else:pin(CASE/(stem+'.csv'),b)


@lru_cache()
def clock():
    assert roster()[E].train==(5,18) and roster()[E].test==(16,)
    a=pd.read_csv(ROOT/'leaders.csv')
    q=a[(a.epic==E)&(a.sign==1)]
    assert len(q)==1
    v=q.iloc[0]
    return v['first'],v.p,v.d


def centers(c):
    z,p,d=clock()
    # All intervals come from the previously admitted C5 and C18 visits.
    if c==5:indices=(0,1,2)
    elif c==18:indices=(50,51,52)
    else:raise ValueError('Discovery campaigns only')
    return [(j,z+.5*p*j)for j in indices]


def primary_mask(t,c,wide=1.05):
    z,p,d=clock()
    k=abs(phase(t,p*.5,z))<wide*d+CAD
    for u in known(c):k|=abs(t-u[0])<wide*u[1]+CAD
    return k


@lru_cache()
def known(c):
    assert c in (5,18)
    q=pd.read_csv(ROOT/'known_models.csv')
    return [(a.center,a.duration)for a in q[(q.epic==E)&(q.campaign==c)].itertuples()]


def base_keep(t,c):
    k=np.ones(len(t),bool)
    for u,d in known(c):k&=abs(t-u)>.67*d+.64*CAD
    return k


@lru_cache()
def receipts():
    tab=pd.read_csv(D/'pdc_inputs.csv')
    master=sample();v=master[E]
    refs={}
    for row in tab.itertuples():
        if row.channel!=CH or row.code not in (5,18):continue
        r=master[row.epic]
        if row.code not in r.train or row.code in r.test:
            raise ValueError('Non-discovery receipt')
        sep=3600*np.hypot((float(v.ra)-float(r.ra))*np.cos(np.deg2rad(float(v.dec))),
                           float(v.dec)-float(r.dec))
        if row.epic!=E and sep<105.:continue
        refs[(row.epic,row.code)]=dict(epic=row.epic,campaign=row.code,channel=row.channel,
                        ra=r.ra,dec=r.dec,sep_arcsec=sep,sha256=row.sha256,n=row.n)
    assert (E,5)in refs and (E,18)in refs
    return refs


def load(e,c):
    r=receipts().get((e,c))
    if r is None:raise ValueError('No existing channel receipt')
    z,m=pdc.load(e,c)
    assert m['channel']==CH and m['sha256']==r['sha256']
    return {key:np.array(value,dtype=(int if key=='SAP_QUALITY' else float))
            for key,value in z.items()}


@lru_cache()
def frame(c):
    h=load(E,c);t=h['TIME'];q=h['SAP_QUALITY']
    x,m=optics_fetch.source(E,c,'FCOR')
    assert m['sha256']==expected()[E,c]['FCOR']
    a=x['TIME'].astype(float);b=x['FCOR'].astype(float);flags=x['QUALITY'].astype(int)
    valid=np.isfinite(t);ix=np.isfinite(a)
    def mapping(t0,v):
        good=np.isfinite(t0)
        indices=cKDTree(t0[good,None]).query(t[valid,None])[1]
        match=abs(t0[good][indices]-t[valid])<.0001
        target=np.full(len(t),np.nan)
        j=np.where(valid)[0][match]
        target[j]=v[good][indices[match]]
        return target
    fc=mapping(a,b)
    fl=mapping(a,flags);fl[~np.isfinite(fl)]=2**30
    shared=valid&np.isfinite(fc);assert shared.sum()>2000
    raw,_,_=original(E,c)
    sff=mapping(*raw['K2SFF'])
    x=pd.DataFrame(dict(campaign=c,row=np.arange(len(t)),time=t,q=q,fq=fl.astype(int),
                        x=h['POS_CORR1'],y=h['POS_CORR2'],cx=h['MOM_CENTR1'],cy=h['MOM_CENTR2'],SFF=sff))
    for col,f in [('FCOR',fc),('PDC',h['PDCSAP_FLUX']),('SAP',h['SAP_FLUX'])]:
        good=(f>0)&valid&np.isfinite(f)&((q&MASK)==0)
        x[col]=1.e6*(f/np.median(f[good])-1.)
    x=x[valid].copy().reset_index(drop=True)
    k=((x.q.to_numpy()&(1048576|524288|32768))!=0)
    gaps=np.r_[x.time.to_numpy()[k],.5*(x.time.to_numpy()[1:]+x.time.to_numpy()[:-1])[np.diff(x.time)>1.5*CAD]]
    x['reset_h']=24*cKDTree(gaps[:,None]).query(x.time.to_numpy()[:,None])[0]
    x['prior_free']=base_keep(x.time.to_numpy(),c)
    return x


def supported(frame,label,model):
    # A common leave-out is evaluated separately for each independent
    # reduction to expose how contradictory depth estimates can arise.
    q=frame.q.to_numpy();fq=frame.fq.to_numpy();y=frame[label].to_numpy()
    good=np.isfinite(y)&frame.prior_free.to_numpy()
    if label!='SFF':good &= ((fq if label=='FCOR'else q)&MASK)==0
    if model=='own':good &= (fq if label=='FCOR'else q)==0
    if model in ('common','buffer'):
        good &= (q==0)&(fq==0)
    if model=='buffer':good &= frame.reset_h.to_numpy()>1.15*CAD*24.
    return good
