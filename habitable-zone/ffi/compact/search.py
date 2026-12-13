"""Sign-symmetric paired-event search. No external test data opened."""
import ctypes as c
import datetime, hashlib, json, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter1d
from freeze import digest as sha
B=Path('train')
W=Path('scores');W.mkdir(exist_ok=True)
S=144
def mad(t):
    return 1.4826022*np.median(abs(t-np.median(t)))
def sigstep(t):
    return mad(np.diff(t))/np.sqrt(2)
def getmeta(g):
    m=json.loads((B/f'{g}.json').read_text());assert int(m['source_id'])==g
    assert all(1<=int(s)<=55 for s in m['sectors'])
    ids=set()
    for e in m['sectors'].values():
        tic=str(e['header']['TICID']).strip()
        if tic.isdigit() and int(tic)>0:ids.add(int(tic))
    return m,sorted(ids)
def inspect_photometry(g,mode='combo'):
    p=B/f'{g}.npz'
    meta,ids=getmeta(g)
    assert sha(p)==meta['extraction_sha256']
    curves=[]
    with np.load(p,allow_pickle=False) as h:
        assert set(h.files)==set(meta['sectors'])
        for s in sorted(h.files,key=int):
            u=h[s];q=(u['f']==0)&np.isfinite(u['t'])
            if q.sum()<200:continue
            a=u['a'].astype('d');f=u['p'].astype('d');t=u['t']
            aa=np.isfinite(a)&q;ff=np.isfinite(f)&q
            if max(aa.sum(),ff.sum())<200:continue
            if mode=='ap' or ff.sum()<.85*aa.sum():x=a;opt=0.
            elif mode=='psf' or aa.sum()<.85*ff.sum():x=f;opt=1.
            else:
                good=aa&ff
                if good.sum()<200:continue
                # robust variance-optimal linear combination, per-sector
                sa=sigstep(a[good]);sp=sigstep(f[good]);sd=sigstep(f[good]-a[good])
                if sa<=0 or sp<=0 or sd<=0:continue
                opt=np.clip(.5+.5*(sa**2-sp**2)/sd**2,0.,1.)
                x=opt*f+(1-opt)*a
            q&=np.isfinite(x)
            t=t[q];x=x[q]
            if len(x)<200:continue
            y0=np.median(x)
            if not .5<y0<1.5:continue
            x=x/y0-1
            z=np.argsort(t);t=t[z];x=x[z]
            dt=np.median(np.diff(t))
            if not 7.<dt*1440<32:continue
            sigma=sigstep(x)
            if not 5e-6<sigma<.16:continue
            # Winsorization is symmetric about the median. Outlying cadence
            # amplitudes cannot directly contribute more than 5 sigma.
            y=np.clip(-x,-5*sigma,5*sigma)
            csum=np.concatenate(([0.],np.cumsum(y)))
            grid=np.arange(round(t[0]*S),round(t[-1]*S)+1,dtype='i4')
            curves.append((int(s),t,csum,grid,dt,sigma,float(opt)))
    return curves
def filter_evs(curves,dur):
    first=min(c[3][0] for c in curves)
    last=max(c[3][-1] for c in curves)
    out=np.zeros((last+1-first,3),dtype='f4')
    d=dur/24
    for s,t,cs,grid,dt,sigma,opt in curves:
        # Local sidebands have an inner gap. Requiring both sides reduces
        # systematics near gaps, sacrificing some partial transits.
        a,b,l,r,i,j=np.searchsorted(t,np.array([-2.75,-.72,-.5,.5,.72,2.75])[:,None]*d+grid[None,:]/S)
        nc=r-l;nl=b-a;nr=j-i
        ok=(nc>=.55*d/dt)&(nl>=.68*d/dt)&(nr>=.68*d/dt)
        if ok.sum()<100:continue
        with np.errstate(invalid='ignore',divide='ignore'):
            amp=(cs[r]-cs[l])/nc-.5*((cs[b]-cs[a])/nl+(cs[j]-cs[i])/nr)
            norm=np.sqrt(1./nc+.25*(1./nl+1./nr))*sigma
            q=amp[ok]/norm[ok]
        sc=max(1.,mad(q))
        ind=grid[ok]-first
        out[ind,0]=q/sc;out[ind,1]=1/(norm[ok]*sc);out[ind,2]=s
    return out,first
k=c.CDLL(str(Path('matcher.so').resolve())).score
k.argtypes=[c.c_void_p,c.c_int,c.c_void_p,c.c_int,c.c_double,c.c_double,c.c_double,c.c_void_p];k.restype=c.c_int
def find(a,t0,dur,pl,ph,sgn,cap=54):
    s=a[:,0]*sgn
    # Confine seeds to crest of a distinct episode.
    limit=2.52
    ids=np.flatnonzero((s>limit)&(s>=maximum_filter1d(s,2*max(4,int(.9*dur*S/24))+1)))
    if len(ids)<2:return []
    order=ids[np.argsort(-s[ids],kind='stable')]
    count={};keep=[]
    for i in order:
        sec=int(a[i,2])
        if count.get(sec,0)>=12:continue
        count[sec]=count.get(sec,0)+1;keep.append(int(i))
        if len(keep)>=cap:break
    ix=np.array(sorted(keep),dtype='i4')
    dest=np.zeros((len(ix)*(len(ix)-1)//2,14),dtype='d')
    n=k(a.ctypes.data,len(a),ix.ctypes.data,len(ix),pl*S,ph*S,float(sgn),dest.ctypes.data)
    assert 0<=n<=len(dest)
    if n==0:return []
    p=dest[:n]
    peaks=[]
    for idx in np.argsort(-p[:,6])[:20]:
        u,v,cycles,p0,z,drop,rank,depth,chi,N,above,nsec,strong,weak=p[idx]
        epoch=(u+t0)/S;per=p0/S
        if any(abs(d['period']-per)<4e-6*per for d in peaks):continue
        peaks.append(dict(sign=sgn,period=per,epoch=epoch,dur=dur,z=z,drop=drop,rank=rank,ppm=1e6*depth,chi=chi,nev=int(N),n22=int(above),nsec=int(nsec),maxz=strong,minz=weak,nseeds=len(ix)))
        if len(peaks)>=6:break
    return peaks
def scan(star,bad,known,mode='combo'):
    g=star.source_id
    meta,ids=getmeta(g)
    tic=ids[0] if ids else 0
    iscontrol=isinstance(star.control,str) and len(star.control)>0
    summary=dict(source_id=g,tic=tic,name=star.control if iscontrol else '',seq=star.Index,nplan=star.n,nok=len(meta['sectors']),fail=len(meta['fail']),mode=mode,skip='')
    if not iscontrol:
        if set(ids)&bad:summary['skip']='2minTIC'
        elif set(ids)&known:summary['skip']='knownTIC'
        elif len(ids)>1:summary['skip']='mixedTIC'
    if summary['skip']:return summary,[]
    curves=inspect_photometry(g,mode)
    if len(curves)<2:summary['skip']='fewer_than_2_sectors';return summary,[]
    noise=[sigma*np.sqrt(dt*24) for s,t,cs,grid,dt,sigma,opt in curves]
    span=sum(len(t)*dt for s,t,cs,grid,dt,sigma,opt in curves)
    summary.update(n_good=len(curves),hrppm=1e6*np.median(noise),days=span,nphot=sum(len(c[1]) for c in curves))
    tau=24*.0756*star.rad/star.mass**(1/3)
    lo=max(2.5,.75*star.p_venus);hi=min(110.,1.20*star.p_mars)
    P=1.45*star.p_venus
    summary.update(r1z=(.0091577/star.rad)**2*np.sqrt(sum(len(t)/sig**2 for s,t,cs,grid,dt,sig,opt in curves)*tau*P**(1/3)/(24*P)))
    peaks=[]
    for d in (.67,1.,1.5,2.17,3.0,4.3,6.0):
        pl=max(lo,(d/1.37/tau)**3);ph=min(hi,(d/.46/tau)**3)
        if pl>ph:continue
        hist,t0=filter_evs(curves,d)
        for sign in (1,-1):
            for x in find(hist,t0,d,pl,ph,sign):
                x.update(source_id=g,tic=tic,seq=star.Index,mode=mode,td_ratio=d/(tau*x['period']**(1/3)),rp=109.2*star.rad*np.sqrt(x['ppm']/1e6),flux=star.lum/(star.mass*(x['period']/365.25)**2)**(2/3))
                x['hz']=bool(star.p_venus<=x['period']<=star.p_mars)
                peaks.append(x)
    for sign,tt in [(1,'dim'),(-1,'bright')]:
        y=sorted((p for p in peaks if p['sign']==sign),key=lambda v:-v['rank'])
        if not y:continue
        summary.update({tt+'_'+key:y[0][key] for key in ['period','epoch','rank','z','drop','rp','flux','hz','nev','nsec','ppm','dur']})
    return summary,peaks
