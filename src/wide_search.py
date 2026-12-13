"""Sparse transit search on all available time baselines from compact bins.

Use the existing sparsegrid kernel but construct local matched filters from
the sectorwise, masked data. The opposite sign is always run. Trimming bounds
are for triage only and do not constitute a false-alarm characterization.
"""
from sparsegrid import kernel,NAMES,BINS,ROOT,R,mad
from pathlib import Path
import numpy as np,pandas as pd,time,sys,os
from scipy.ndimage import maximum_filter1d
from functools import lru_cache
WD=R/'wide';WD.mkdir(exist_ok=True)
WIDTHS=[1.2,1.65,2.3,3.25,4.5,6.3,8.9,11.5,13.5]
def tables(tic):
    with np.load(ROOT/f'{tic}.npz') as a:
        t,y,w,ss=[a[v]for v in ['t','y','w','sec']]
        tau=float(a['tau1'])
    bag=[]
    for sec in np.unique(ss):
        m=ss==sec;tt=t[m];f=y[m];wt=w[m]
        if len(f)<50:continue
        assert (np.diff(tt)>0).all()
        rel=tt-tt.mean()
        wn=np.median(wt)
        cs=np.zeros((len(tt)+1,5))
        cs[1:]=np.cumsum(np.c_[wt,rel*wt,rel**2*wt,f*wt,f*rel*wt],axis=0)
        ids=np.arange(round(tt.min()*BINS),round(tt.max()*BINS)+1,dtype=int)
        bag.append((int(sec),tt,wn,cs,ids))
    return bag,tau
def win(tt,wn,cs,ids,hours):
    d=hours/24.
    a,b,c,e,f,g=np.searchsorted(tt,ids[None,:]/BINS+d*np.array([-1.74,-.65,-.45,.45,.65,1.74])[:,None])
    mid=cs[e]-cs[c];side=cs[g]-cs[f]+cs[b]-cs[a]
    n,x,u,y,z=(side+mid).T;v,r,_,m,_=mid.T
    exp=wn*(120.*d)
    valid=(v>.30*exp)&((n-v)>.63*exp)&(e-c>=3)&((g-f)+(b-a)>=6)
    if not valid.any():return
    clear=(b-a>.17*120*d)&(g-f>.17*120*d)
    with np.errstate(all='ignore'):
        xc=u-x*x/n
        bx=r-v*x/n
        info=v-v*v/n-bx*bx/xc
        du=-m+v*y/n+bx*(z-x*y/n)/xc
        zz=du/np.sqrt(info)
    valid&=(info>.053*exp)&np.isfinite(zz)
    if valid.sum()<15:return
    # Allow both correlated residuals and any optimistic time-bin errors.
    scale=max(1.,mad(zz[valid]))
    return ids[valid],zz[valid]/scale,np.sqrt(info[valid])/scale,clear[valid]
def peaks(X,ix,offset,sign,tau,hours,pmin,pmax,nmin):
    m=len(ix)
    if m<2:return
    cap=m*(m-1)//2
    out=np.empty((cap,len(NAMES)))
    k=kernel()(X.ctypes.data,len(X),ix.ctypes.data,m,pmin*BINS,pmax*BINS,float(sign),nmin,cap,out.ctypes.data)
    assert k>=0
    if k==0:return
    # keep the best in each of 12-42, 42-160, and longer.
    o=out[:k];p=o[:,3]/BINS
    retain=[]
    for r in [(p<=42.),(p>42.)&(p<=160.),(p>160.)]:
        q=np.flatnonzero(r)
        if len(q):retain.extend(q[np.argsort(-o[q,7])[:8]])
    o=o[retain]
    return np.c_[o,np.full((len(o),4),[sign,hours,nmin,m])]
def screen(tic):
    f=WD/f'{tic}.npz'
    if f.exists():return
    bag,tau=tables(tic);hits=[]
    if len(bag)>=2:
        offset=min(u[-1][0] for u in bag)
        stop=max(u[-1][-1] for u in bag)
        X=np.zeros((stop-offset+1,4))
        for h in WIDTHS:
            pmin=max(12.,(h/24./(tau*1.78))**3)
            pmax=min(730.,(h/24./(tau*.28))**3)
            if pmin>pmax:continue
            minus=[];plus=[];allids=[]
            size=2*int(np.ceil(.87*h/24.*BINS))+1
            for sec,tt,wn,cs,ind in bag:
                r=win(tt,wn,cs,ind,h)
                if not r:continue
                ids,z,w,c=r;ids=ids-offset;allids.append(ids)
                X[ids,0]=z;X[ids,1]=w;X[ids,2]=c;X[ids,3]=sec
                for sign,arr in [(1,plus),(-1,minus)]:
                    zz=sign*z
                    if zz.max()<=3.:continue
                    q=np.flatnonzero((zz>3.)&(zz>=maximum_filter1d(zz,size)))
                    if len(q):arr.extend(ids[q[np.argsort(-zz[q])[:14]]])
            for sign,arr in [(1,plus),(-1,minus)]:
                if len(arr)<2:continue
                ids=np.asarray(arr,dtype='i4')
                ix=np.sort(ids[np.argsort(-sign*X[ids,0])[:52]])
                for nmin in [2,3]:
                    a=peaks(X,ix,offset,sign,tau,h,pmin,pmax,nmin)
                    if a is not None:hits.append(a)
            for ids in allids:X[ids]=0.
    out=np.empty((0,len(NAMES)+4))
    if hits:
        out=np.vstack(hits);out[:,0:2]+=offset
    # First four columns are absolute template grid indices, cycle divisor, and grid spacing.
    tmp=f.with_suffix('.tmp')
    with tmp.open('wb') as g:np.savez_compressed(g,H=out,tau=tau,nsec=len(bag))
    tmp.replace(f)
    return len(out)
def run(low,high):
    cohort=pd.read_csv(R/'search_cohorts.csv')
    q=cohort.iloc[low:high]
    begin=time.monotonic();n=0
    for t in q.tic:
        if not (ROOT/f'{t}.npz').exists():continue
        a=screen(t)
        if a is None:continue
        n+=1
        if n%50==0 or n in [1,5,10]:print(n,t,a,round(time.monotonic()-begin,2),flush=True)
    print('done',len(q),n,flush=True)
def collect(selected=None):
    hits=[]
    for f in sorted(WD.glob('*.npz')):
        tic=int(f.stem)
        if selected and tic not in selected:continue
        with np.load(f) as u:
            h=u['H'];t=float(u['tau']);s=int(u['nsec'])
        if not len(h):continue
        hits.append(np.c_[h,np.broadcast_to([tic,t,s],(len(h),3))])
    a=pd.DataFrame(np.vstack(hits),columns=NAMES+' sign duration mintr seeds tic tau nsec'.split())
    for v in ['sign','k','n','n3','mintr','seeds','tic','nsec','nsec3','n4','n5','clear']:a[v]=a[v].astype('i8')
    a['period']=a.P/BINS;a['epoch']=a.i/BINS;a['tend']=a.j/BINS
    a['ppm']=a.depth*1.e6;a['dr']=a.duration/(24.*a.tau*np.cbrt(a.period))
    return a.drop(columns=['P','i','j','depth'])
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg.startswith('test'):
            for t in [164767175,356158613,197591675,80682484,117938087,28116365]:
                start=time.monotonic();n=screen(t)
                print(t,n,round(time.monotonic()-start,2))
                print(collect({t}).sort_values('rank',ascending=False).drop_duplicates(['sign','mintr'])[['sign','mintr','period','rank','n3','ppm']].round(4).to_string(index=False))
        else:run(*map(int,arg.split(':')))
