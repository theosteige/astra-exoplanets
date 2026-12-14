"""Read only allocated CHEOPS/TESS discovery products and remove catalog transit windows."""
from collections import defaultdict
from functools import lru_cache
from types import SimpleNamespace as Row
import io,math,json
from pathlib import Path
import numpy as np
from scipy.ndimage import median_filter
from ch_fetch import roster,paths,tess_base,C,read,sha,LOCK,RAW
from common import mad,phase
from search import clean
from native import scale_sap
def num(v):
    try:return float(v)
    except (ValueError,TypeError):return float('nan')
@lru_cache(None)
def star(tic):
    v=dict(roster()[0][tic]);v['tic']=tic
    for key in ['p_in','p_gh','p_max','p_out','mass','tau','teff','rad','tmag','ra','dec']:v[key]=float(v[key])
    return Row(**v)
@lru_cache(None)
def refs():
    known=defaultdict(list);masks=defaultdict(list);extra=defaultdict(list)
    for x in read(C/'controls.csv'):
        t=int(x['tic']);p=num(x['pl_orbper']);w=num(x['pl_trandur'])
        if not .08<p<4000.:continue
        if not .1<w<24:w=star(t).tau*24*p**(1./3.)
        a=Row(p=p,e=float(x['pl_tranmid'])-2457000.,width=w,name=x['pl_name'],depth=num(x['depth']))
        known[t].append(a);masks[t].append(a)
    for x in read(C/'published.csv'):
        t=int(x['tic']);p=num(x['p']);b=num(x['e']);w=num(x['width'])
        extra[t].append(Row(p=p,e=b,source=x['source'],name=x['name']))
        if x['source'] not in ('nasa_toi','exo_toi','exo_ctoi','outer')or not .08<p<1200 or not math.isfinite(b):continue
        if any(abs(a.p/p-1)<.0001 and abs(math.remainder(a.e-b,p))<.01 for a in masks[t]):continue
        if not .1<w<24:w=star(t).tau*24*p**(1./3.)
        masks[t].append(Row(p=p,e=b,width=w,name=x['name']))
    return known,masks,extra
def msk(tic,t,unmask=0.):
    out=np.zeros(len(t),bool)
    for a in refs()[1][tic]:
        if unmask and abs(a.p/unmask-1)<.004:continue
        # Allow extra ephemeris uncertainty for TTV-rich AU Mic and TOI-178.
        fac=1.22 if tic in [441420236,251848941] else .85
        out|=abs(phase(t,a.p,a.e))<min(fac*a.width/24.,.18*a.p)
    return out
def read_visit(key,ap):
    p,m=paths(key,ap);b=p.read_bytes();meta=json.loads(m.read_bytes())
    if meta['extract']!=sha(b) or meta['lock']!=LOCK or meta['file_key']!=key or meta['aperture']!=ap:raise ValueError('CHEOPS digest')
    with np.load(io.BytesIO(b)) as a:return {n:a[n]for n in a.files}
def raw(x,strict=True):
    t=x['BJD_TIME']-2457000.;f=x['FLUX'];e=x['FLUXERR']
    ok=(x['STATUS']==0)&(x['EVENT']==0)&np.isfinite(t+f+e)&(f>0)&(e>0)
    if ok.sum()<18:return
    t=t[ok];f=f[ok];e=e[ok]
    cad=np.median(np.diff(t));mid=np.median(f);f=(f/mid-1)*1e6;e=e/mid*1e6
    w=max(.6*np.median(e),mad(np.diff(f))*.70710678)
    bad=(abs(f-np.roll(f,-1))>8*w)&(abs(f-np.roll(f,1))>8*w)&(abs(np.roll(f,1)-np.roll(f,-1))<3*w)
    bad[0]=bad[-1]=False
    if strict:
        # The permissive discovery pilot retained orbit-edge spikes of up to 5e5 ppm.
        # A short running median removes impulsive excursions, never a sustained flat transit floor.
        local=median_filter(f,size=15,mode='reflect')
        bad|=abs(f-local)>np.maximum(8.5*w,8.5*e)
        # Remove locally anomalous stray light or pointing without using the sign of the flux.
        for z in [x['BACKGROUND'][ok],(x['CENTROID_X']-x['LOCATION_X'])[ok],(x['CENTROID_Y']-x['LOCATION_Y'])[ok]]:
            valid=np.isfinite(z);r=mad(z[valid])
            if valid.sum()>=.90*len(z)and r>1.e-12:
                bad|=~valid|(abs(z-np.median(z[valid]))>9*r)
    roll=np.radians(x['ROLL_ANGLE'][ok])
    bases=[g(k*roll)for k in (1,2,3)for g in (np.sin,np.cos)]
    for n in ['BACKGROUND','CONTA_LC','SMEARING_LC','DARK']:bases.append(x[n][ok])
    for d in ['X','Y']:bases.append((x['CENTROID_'+d]-x['LOCATION_'+d])[ok])
    cols=[]
    for v in bases:
        q=np.isfinite(v)
        if q.sum()<.95*len(v):continue
        mid=np.median(v[q]);r=mad(v[q])
        if not r>1.e-12:continue
        cols.append(np.clip((np.where(q,v,mid)-mid)/r,-7.,7.))
    cov=np.array(cols).T if cols else np.zeros((len(t),0))
    return Row(t=t,f=f,e=e,cad=cad,wn=w,bad=bad,cov=cov)
def bin_visit(a,tic,unmask=0.,scale=4.):
    if a is None:return
    q=~(a.bad|msk(tic,a.t,unmask))
    if q.sum()<18:return
    t=a.t[q];y=a.f[q];dy=a.e[q];v=a.cov[q]
    # Fixed time bins, never compress gaps or bridged CHEOPS orbits into one bin.
    step=max(scale/1440.,(a.t[-1]-a.t[0])/375.,a.cad*.96)
    m=np.floor((t-a.t[0])/step).astype('i4');_,ids=np.unique(m,return_inverse=True)
    n=np.bincount(ids)
    def avg(v):return np.bincount(ids,weights=v)/n
    tt=avg(t);yy=avg(y)
    if len(tt)<13:return
    white=np.maximum(np.sqrt(avg(dy**2)/n),a.wn/np.sqrt(n))
    return Row(t=tt,y=yy,e=white,N=n,cad=a.cad,tr=np.c_[[avg(c)for c in v.T]].T if v.shape[1] else np.zeros((len(tt),0)),binning=step)
def tess_path(t,s):
    p=tess_base(t,s)
    if p.exists():return p
    for kind in ['spoc','tglc','cut']:
        new=RAW/kind/str(t)/p.name
        if new.is_file():return new
    return p
def tess_curve(tic,unmask=0.,raw=False,allow=False):
    seq={}
    for t,s in roster()[3]:
        if t!=tic:continue
        p=tess_path(t,s)
        if not p.exists():
            if allow or p.with_suffix('.absent').is_file():continue
            raise FileNotFoundError(p)
        b=p.read_bytes();m=json.loads(p.with_suffix('.json').read_bytes())
        if int(m['sector'])!=s or int(m['tic'])!=t or sha(b)!=m['extracted_sha']:raise ValueError('TESS digest')
        with np.load(io.BytesIO(b))as a:
            ts=a['t'];f=a['raw']if raw else a['f']
            first=clean(ts,f,star(t),refs()[1][t],unmask)
            if first is None:continue
            seq[s]=scale_sap(first,m.get("crowd"))if raw else first
    return seq
