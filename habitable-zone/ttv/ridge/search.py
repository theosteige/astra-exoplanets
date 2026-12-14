"""Paired event search with exposure integration and exactly symmetric signed trials."""
from pathlib import Path
import math,sys,time,io,gzip,json,ctypes as c
from itertools import product
from functools import lru_cache
from normalize import *
from scipy.ndimage import maximum_filter1d
from scipy.optimize import minimize
import subprocess
DIR=Path(__file__).resolve().parent
if not(DIR/'dense.so').exists():subprocess.run(['sh',str(DIR/'build.sh')],check=True)
lib=c.CDLL(str(DIR/'dense.so'))
P,I,D=c.c_void_p,c.c_int,c.c_double
lib.series.argtypes=[P,P,I,D,D,D,D,D,D,I,P];lib.series.restype=None
lib.recurrent.argtypes=[P,P,I,P,I,D,D,D,D,P];lib.recurrent.restype=I
lib.profile.argtypes=[P,I,P,P,I,P,P,I];lib.profile.restype=None
lib.phgrid.argtypes=[P,P,I,P,P,I,P,D,D,D,D,P];lib.phgrid.restype=None
S=288
def profiles(curves,dur,bins=S,amp=.84):
    start=int(np.floor(min(u.time[0]for u in curves)*bins));end=int(np.ceil(max(u.time[-1]for u in curves)*bins))
    levels=np.zeros((end-start+1,2),dtype='f4');parts=[];scatters=[]
    for u in curves:
        a=round(u.time[0]*bins)-start;b=round(u.time[-1]*bins)+1-start
        arr=levels[a:b]
        assert u.time.flags['C_CONTIGUOUS']and u.y.flags['C_CONTIGUOUS']and u.time.dtype==u.y.dtype==np.float64
        lib.series(u.time.ctypes.data,u.y.ctypes.data,len(u.time),u.dt,u.sig,dur/24.,.115,(a+start)/bins,1./bins,len(arr),arr.ctypes.data)
        ok=arr[:,1]>0
        if ok.sum()<120:arr.fill(0);continue
        noise=max(1.,float(mad(arr[ok,0])))
        arr/=noise
        # The measured control offsets motivate a conservative response prior for TARS.
        if u.product=='TARS':arr[:,1]*=amp
        scatters.append(noise);parts.append((a,b,u.sec))
    return levels,start,np.ascontiguousarray(parts,dtype='i4'),scatters
def crests(y,parts,dur,sgn,bins=S,cap=60,min_z=1.84):
    ix=[];m=2*max(3,round(.87*dur*bins/24))+1
    for a,b,sec in parts:
        z=y[a:b,0]*sgn
        best=np.flatnonzero((z>min_z)&(z>=maximum_filter1d(z,m)))
        if not len(best):continue
        order=best[np.argsort(-z[best],kind='stable')[:max(13,int(1.35*cap/len(parts)))]]
        ix.extend((z[v],int(a+v))for v in order)
    take=sorted(ix,key=lambda x:(-x[0],x[1]))[:cap]
    return np.asarray(sorted(x[1]for x in take),dtype='i4')
lib.dense.argtypes=[P,P,I,P,I,D,P];lib.dense.restype=None
def scored(r,curves,mode='main',cap_extra=20,grid=True):
    if len(curves)<2:return []
    tau=.0756*24*r.rad/r.mass**(1/3)
    p0,p1=max(.90*r.p_venus,2.7),min(185.,1.09*r.p_mars)
    if mode=='control':p0=min(p0,6.);p1=max(p1,40.)
    dlim=(.0091577*2.5/r.rad)**2
    allpeaks=[];baseline=curves[-1].time[-1]-curves[0].time[0]
    # Retain short grazing candidates as well as near-central events.
    for dur in [.585,.77,1.00,1.30,1.69,2.20,2.86,3.72,4.83,6.28,8.17]:
        lo=max(p0,(dur/(tau*1.23))**3);hi=min(p1,(dur/(tau*.49))**3)
        if lo>=hi:continue
        arr,offset,parts,red=profiles(curves,dur)
        if len(parts)<2:continue
        if grid and len(parts)>=2:
            lower=max(lo,(dur/(tau*1.0))**3)
            upper=min(hi,(dur/(tau*.675))**3)
            if lower<upper:
                allpeaks.extend(fullscan(arr,offset,parts,red,lower,upper,baseline,r,dur,tau))
        cap=cap_extra+min(77,max(30,12*len(parts))) if lo>=9 else cap_extra+min(55,max(28,10*len(parts)))
        for sgn in [1,-1]:
            ix=crests(arr,parts,dur,sgn,cap=cap)
            if len(ix)<2:continue
            out=np.empty((len(ix)*(len(ix)-1)//2,16),dtype='d')
            n=lib.recurrent(arr.ctypes.data,parts.ctypes.data,len(parts),ix.ctypes.data,len(ix),lo*S,hi*S,sgn,dlim,out.ctypes.data)
            assert 0<=n<=len(out)
            for j in np.argsort(-out[:n,6])[:12]:
                u,v,k,p,z,drop,rank,depth,chi,nev,above,nsec,high,worst,nsig,err=out[j]
                per=p/S;ep=(offset+u)/S;span=(v-u)/S
                rp=r.rad/.0091577*np.sqrt(depth);flux=r.lum/(r.mass*(per/365.25)**2)**(2./3)
                allpeaks.append(dict(method="pair",sign=sgn,period=per,epoch=ep,duration=dur,z=z,rank=rank,drop=drop,depth=depth,err=err,chi=chi,n=int(nev),nsec=int(nsec),nsig=int(nsig),positive=int(above),high=high,worst=worst,span=span,cycles=int(k),rp=rp,flux=flux,red=float(np.median(red)),ns=int(len(ix)),ratio=dur/(tau*per**(1/3))))
    # Suppress duplicate clocks while retaining distinct alternate cycle counts.
    result=[]
    for sgn in [1,-1]:
        chosen=[];y=sorted((v for v in allpeaks if v['sign']==sgn),key=lambda a:-a['rank'])
        for v in y:
            if any(abs(u['period']-v['period'])*baseline/v['period']<.68*max(u['duration'],v['duration'])/24 and abs((u['epoch']-v['epoch']+.5*u['period'])%u['period']-.5*u['period'])<.80*max(u['duration'],v['duration'])/24 for u in chosen):continue
            chosen.append(v)
            if len(chosen)>=20:break
        result.extend(chosen)
    return result
def stats(curves):
    return dict(nvisit=len(curves),n_bank=sum(u.bank>0 for u in curves),n_clean=sum(u.corrected for u in curves),n_periodic=sum(u.periodic for u in curves),n_tars=sum(u.product=='TARS'for u in curves),npts=sum(len(u.time)for u in curves),days=sum(u.dt*len(u.time)for u in curves),hour_ppm=np.median([u.sig*np.sqrt(u.dt*24)*1.e6 for u in curves])if curves else None)
def summarize(peaks,sign):
    q=[p for p in peaks if p['sign']==sign]
    if not q:return '—'
    y=q[0];return ' '.join([str(round(y['period'],5)),str(round(y['rank'],2)),str(round(y['z'],2)),str(round(y['rp'],2)),str(y['n'])])


def fullscan(arr,offset,parts,red,lo,hi,baseline,r,dur,tau):
    # Grid steps limit the timing drift across the discovery baseline.
    span=np.log(hi/lo);step=max(1.,.285*dur*S/24.)
    n=1+int(np.ceil(span*baseline*24./(.345*dur)))
    periods=S*lo*np.exp(np.linspace(0.,span,n))
    out=np.zeros((n,2,8))
    lib.dense(arr.ctypes.data,parts.ctypes.data,len(parts),periods.ctypes.data,n,step,out.ctypes.data)
    found=[]
    for idx,sgn in enumerate((1,-1)):
        y=out[:,idx,0]
        pick=np.flatnonzero((y>4.1)&(y>=maximum_filter1d(y,5)))
        for k in pick[np.argsort(-y[pick],kind='stable')[:16]]:
            rank,z,drop,t,depth,err,nev,nphase=out[k,idx]
            p=periods[k]/S;ep=(offset+t)/S
            rad=r.rad/.0091577*np.sqrt(depth)
            found.append(dict(method='grid',sign=sgn,period=p,epoch=ep,duration=dur,z=z,rank=rank,drop=drop,depth=depth,err=err,n=int(nev),span=baseline,rp=rad,red=float(np.median(red)),ratio=dur/(tau*p**(1/3)),grid_n=n,grid_phase=int(nphase)))
    return found

from types import SimpleNamespace
from functools import lru_cache
from math import sqrt
CHECK=Path('checks')
def data_for(cs,response=.84):
    return [(q.sec,q.time,q.y/(response if q.product=='TARS'else 1.),q.dt,q.sig/(response if q.product=='TARS'else 1.))for q in cs]
def window(raw,ep,p,d,sign=1,half=3.45,exclude=None):
    rows=[];coef=[];labels=[]
    for sec,t,y,dt,sig in raw:
        for k in range(math.ceil((t[0]-ep)/p),math.floor((t[-1]-ep)/p)+1):
            if exclude and k%exclude==0:continue
            center=ep+k*p
            l,r=np.searchsorted(t,center+np.array([-1.,1.])*min(half*d/24.,.46*p))
            x=(t[l:r]-center)*24
            if len(x)<9 or min(sum(x<-.6*d),sum(x>.6*d))<2 or (abs(x)<.75*d).sum()<.45*d/24/dt:continue
            xx=x.mean();dx=x-xx;ss=dx@dx
            if ss<=1e-12:continue
            u=sign*y[l:r]
            resid=u-u.mean()-(u@dx/ss)*dx
            outer=resid[abs(x)>.85*d]
            sc=max(sig,.8*mad(outer))if len(outer)>=4 else sig
            coef.append((k,dt*24,sc**-2,xx,1/ss,1/len(x)))
            rows.append(np.column_stack((x,resid)))
            labels.append((sec,k,center,len(x),sc))
    if not rows:return
    c=np.ascontiguousarray(coef,dtype='d')
    mid=round(np.average(c[:,0],weights=c[:,2]/c[:,1]));span=max(np.ptp(c[:,0]),1.)
    c[:,0]=(c[:,0]-mid)/span
    return SimpleNamespace(p=p,ep=ep,d=d,mid=mid,span=span,coef=c,labels=labels,obs=np.ascontiguousarray(np.vstack(rows),dtype='d'),ends=np.ascontiguousarray(np.cumsum([len(x)for x in rows]),dtype='i4'))
def calc(w,trial,detail=False):
    a=np.ascontiguousarray(np.atleast_2d(trial),dtype='d')
    assert a.shape[1]==4 and np.all(a[:,2:]>0)
    z=np.zeros((len(a),len(w.coef) if detail else 1,2))
    lib.profile(w.obs.ctypes.data,len(w.ends),w.ends.ctypes.data,w.coef.ctypes.data,len(a),a.ctypes.data,z.ctypes.data,int(detail))
    return z if detail else z[:,0]
def adjust(w,d0):
    d=w.d
    grid=np.array(list(product(np.array([-.25,0.,.25])*d,np.linspace(-.52,.52,7)*d,np.array([.57,.78,.97,1.18])*d0,[.10,.32])))
    a,b=calc(w,grid).T
    def loss(x):
        c,j=calc(w,x)[0]
        return -c/sqrt(max(j,1.e-12))
    seed=grid[np.argmax(a/np.sqrt(np.maximum(1.e-12,b)))]
    bounds=[(-.47*d,.47*d),(-.91*d,.91*d),(.46*d0,1.26*d0),(.045,.44)]
    best=minimize(loss,seed,method='L-BFGS-B',bounds=bounds,options=dict(ftol=5e-10,maxiter=55))
    return best.x
def rows(w,params):
    if not w:return np.empty((0,7))
    a,b=calc(w,params,True)[0].T
    pk=np.column_stack([w.labels,a,b])
    pk[:,2]+=(params[0]+params[1]*w.coef[:,0])/24.
    return pk[b>1.e-8]
def total(v):
    if not len(v):return dict(n=0,nsec=0,z=0.,depth=0.,err=None,drop=0.,dsec=0.,chi=0.)
    a,b=v[:,5],v[:,6];A,B=a.sum(),b.sum();z=A/sqrt(B)
    def drop(u,i):return float(np.min((A-u)/np.sqrt(np.maximum(B-i,1.e-13))))
    secs,j=np.unique(v[:,0],return_inverse=True)
    return dict(n=len(v),nsec=len(secs),z=z,depth=A/B,err=1/sqrt(B),drop=drop(a,b),dsec=drop(np.bincount(j,weights=a),np.bincount(j,weights=b)),chi=np.sum((a/b-A/B)**2*b)/max(1,len(a)-1),maxw=b.max()/B,peak=(a/sqrt(B)).max(),npos=int(np.sum(a>0)))
def packed(raw):
    t=np.ascontiguousarray(np.concatenate([q[1]for q in raw]))
    y=np.ascontiguousarray(np.concatenate([q[2]for q in raw]))
    end=np.ascontiguousarray(np.cumsum([len(q[1])for q in raw]),dtype='i4')
    pars=np.ascontiguousarray([[q[3],q[4]]for q in raw],dtype='d')
    return t,y,end,pars
def phases(arrays,epochs,p,d,ing,sgn):
    t,y,end,pars=arrays;ep=np.ascontiguousarray(epochs,dtype='d')
    out=np.zeros((len(ep),3))
    lib.phgrid(t.ctypes.data,y.ctypes.data,len(end),end.ctypes.data,pars.ctypes.data,len(ep),ep.ctypes.data,p,d,ing,sgn,out.ctypes.data)
    return out
def measure(raw,ep,p,d,ing,sgn,exclude=None):
    w=window(raw,ep,p,d,sgn,exclude=exclude)
    v=rows(w,np.array([0.,0.,d,ing]))
    return total(v),v
def summary(row,cs,pk,arrays=None,nphase=192,aliases=12):
    raw=data_for(cs);sgn=int(pk['sign'])
    w=window(raw,pk['epoch'],pk['period'],pk['duration'],sgn)
    if not w or len(w.coef)<2:return
    d0=.0756*24*row.rad*(w.p/row.mass)**(1/3)
    x=adjust(w,d0);ep=w.ep+w.p*w.mid+x[0]/24;p=w.p+x[1]/w.span/24;d,ing=x[2:]
    # Rebuild at fixed fitted times, avoiding event-dependent optimization at edges.
    m,v=measure(raw,ep,p,d,ing,sgn)
    if not m['n']or m['depth']<=0:return
    rp=row.rad/.0091577*np.sqrt(m['depth']);flux=row.lum/(row.mass*(p/365.25)**2)**(2/3)
    m.update(epoch=ep,period=p,dur=d,ing=ing,rp=rp,flux=flux,ratio=d/d0,seed=pk,sign=sgn)
    arr=packed(raw) if arrays is None else arrays
    grid=ep+np.append(np.linspace(4*d/24,p-4*d/24,nphase),.5*p)
    results=phases(arr,grid,p,d,ing,sgn)
    sel=results[:-1];ok=(sel[:,2]>=2)&(sel[:,1]>0)
    sample=sel[ok,0]/np.sqrt(sel[ok,1])
    scale=max(1.,float(mad(sample)))if len(sample)>=14 else 1.
    m.update(scale=scale,adjusted=m['z']/scale,adjdrop=m['drop']/scale,adjsec=m['dsec']/scale,nphase=len(sample),zpos=float(max(sample,default=0)),zneg=float(min(sample,default=0)))
    a,b,c=results[-1];m.update(secondary=a/sqrt(b)/scale if b>0 else 0.,sec_n=int(c))
    odd=total(v[v[:,1]%2==1]);even=total(v[v[:,1]%2==0])
    mismatch=((odd['depth']-even['depth'])/np.hypot(odd['err'],even['err'])/scale)if odd['n']and even['n']else None
    m.update(parity=mismatch,odds=odd['n'],evens=even['n'])
    alt=[]
    for k in range(2,aliases+1):
        if p/k<max(.5,d*8/24.):continue
        # All other phases of P/k are disjoint from the original event windows.
        phase_eg=ep+p/k*np.arange(1,k)
        field=phases(arr,phase_eg,p,d,ing,sgn).sum(axis=0)
        if field[1]>0:
            alt.append([k,int(field[2]),float(field[0]/sqrt(field[1])/scale),float(field[0]/field[1])])
    m['aliases']=alt
    m['short']=max((a[2]for a in alt if a[1]>=2),default=0.)
    m['events']=v.tolist()
    return m
def corroborate(out,raw):
    m,v=measure(raw,out['epoch'],out['period'],out['dur'],out['ing'],out['sign'])
    return m
