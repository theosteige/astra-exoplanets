"""Refine selected signed clocks and measure shorter-period exclusive events within discovery only."""
from scan import *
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
def fit_target(g,work,tag='scores',deep=False):
    r=work[g][0];q=saved(g,tag);m=q['metrics'];outcomes=[]
    if m['skip']:return dict(metrics=m,tests=[])
    peaks=q['peaks'];wanted=[]
    for sgn in (1,-1):
        same=[p for p in peaks if p['sign']==sgn]
        selected=[p for p in same if p['rp']<=2.82 and p['rank']>=(5.56 if p['rp']<=1.75 else 5.78)and p['drop']>=3.6]
        if deep:selected=[p for p in same if p['rank']>=5.20 and p['rp']<=3.1]
        # Preserve the strongest positive or negative outlier even outside the radius range.
        if same and same[0]['rank']>7.2 and same[0]not in selected:selected.append(same[0])
        wanted.extend(selected[:9 if deep else 2])
    if not wanted:return dict(metrics=m,tests=[])
    r,meta,cs=load(g,work);arr=packed(data_for(cs));checks={}
    for p in wanted:
        info=summary(r,cs,p,arrays=arr)
        if not info:continue
        info['opposite']=max([x['rank']for x in peaks if x['sign']==-p['sign']]or [0.])
        if info['adjusted']>=6.0 and info['rp']<3. and info['n']>=2:
            for key,method,clean in [('unfiltered','combo',False),('ap','ap',True),('psf','psf',True)]:
                if key not in checks:checks[key]=data_for(load(g,work,method,clean)[2])
                info[key]=corroborate(info,checks[key])
        outcomes.append(info)
    return dict(metrics=m,tests=outcomes)
def dump(info,dst):
    b=(json.dumps(info,allow_nan=False,default=lambda a:a.item())+'\n').encode()
    atomic(dst,gzip.compress(b,compresslevel=4,mtime=0))
def run(lo=1,hi=6785,tag='scores',folder='checks',deep=0):
    folder=Path(folder);folder.mkdir(exist_ok=True)
    work=jobs();start=time.monotonic();cnt=n=0
    for g in list(work)[int(lo)-1:int(hi)]:
        dst=folder/f'{g}.json.gz'
        if dst.exists()or not(Path(tag)/dst.name).exists():continue
        d=fit_target(g,work,tag,bool(int(deep)));dump(d,dst)
        n+=1;cnt+=len(d['tests'])
        if n%50==0 or n==1:print(n,g,work[g][0].survey_id,cnt,round(time.monotonic()-start,2),flush=True)
    print('END',utc(),n,cnt,round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
