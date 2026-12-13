"""Survey-grid noise controls for the long-period searches.
Condition on the original search light curves, masks, sampling and weights.
Remove each best-fitting transit at the actual time stamps. Generate a wild
sign flip in 0.75-1.5 d blocks, shuffled standardized residuals by circular
shifts within each sector, and shifted/transit-injected controls. Search the
entire P>=3 d subset of the original grid, both signs and four widths.
"""
from multi_residual import *
from vet import Window
from prepare import ROOT
from bls import grid as freqgrid,search as single
from time import monotonic
import os,ctypes as ct,subprocess
from pathlib import Path
import sys
W=197591675
BS=U/'bootstrap';BS.mkdir(exist_ok=True)
N=16
@lru_cache(None)
def kern(batch=N):
    src=Path(__file__).parent/'vector_fold.cpp';so=src.with_suffix('.so')if batch==16 else src.with_suffix(f'.{batch}.so')
    if not so.exists()or src.stat().st_mtime>so.stat().st_mtime:
        temp=so.with_suffix(f'.{os.getpid()}.so')
        subprocess.run(['c++','-std=c++17','-O3','-ffast-math','-fPIC','-shared',f'-DLANES={batch}',str(src),'-o',str(temp)],check=True)
        temp.replace(so)
    k=ct.CDLL(str(so.resolve())).fold_many
    p=ct.c_void_p;i=ct.c_int;d=ct.c_double
    k.argtypes=[p,p,p,i,p,p,p,i,i,d,p,i,p]
    k.restype=i
    return k
def many(t,Y,w,tau1,plo=3.,phi=42.,chunk=96,keep=65,nlim=None):
    x=np.ascontiguousarray(t-t.min(),dtype='f8')
    f,m,d=freqgrid(tau1,x.max(),plo,phi,.30,5.)
    if nlim is not None:
        j=np.linspace(0,len(f)-1,nlim).astype(int)
        f=f[j];m=m[j];d=d[j]
    w=np.ascontiguousarray(w,'f4')
    y=np.ascontiguousarray(-Y*w[:,None],'f4')
    n=y.shape[1]
    assert n%4==0 and len(y)==len(t) and np.all(np.isfinite(y))
    sw=w.sum(dtype='f8')
    avg=(y.sum(axis=0,dtype='f8')/sw).astype('f4')
    out=np.zeros(((len(f)+chunk-1)//chunk,2,n,6),'f4')
    ret=kern(n)(x.ctypes.data,w.ctypes.data,y.ctypes.data,len(t),f.ctypes.data,m.ctypes.data,d.ctypes.data,len(f),d.shape[1],sw,avg.ctypes.data,chunk,out.ctypes.data)
    if ret:raise ValueError(ret)
    out=out.transpose(2,1,0,3)
    ix=np.argsort(-out[:,:,:,0],axis=2)[:,:,:keep]
    v=np.take_along_axis(out,ix[:,:,:,None],axis=2)
    k=v[:,:,:,1].astype(int);p=1./f[k]
    phase=(v[:,:,:,2]+.5*v[:,:,:,3])/m[k]%1
    epoch=t.min()+p*phase
    dur=p*v[:,:,:,3]/m[k]
    return np.stack([p,epoch,dur,np.sqrt(v[:,:,:,0]),abs(v[:,:,:,5])],axis=3)
def body(t):
    if t!=W:return cand(t)
    x=pd.read_csv(R/'tic197591675'/'fit'/'main_summary.csv').set_index('param').med
    q=SimpleNamespace(**x.to_dict());q.days=q.dur/24.
    q.depth=-transit(np.zeros(1),q.period,q.k,q.b,q.days,q.u,q.v)[0]
    return q
@lru_cache(None)
def orig(t):
    with np.load(ROOT/(str(t)+'.npz')) as f:
        a=SimpleNamespace(**dict(f))
    a.tau1=float(a.tau1)
    a.q=body(t)
    return a
def mdl(a,p,e):
    q=a.q
    sh=delta(a.t,p,e)
    m=copy(q);m.period=p;m.days=q.days*(p/q.period)**(1/3.)
    return template(m,sh,1./120)*q.depth*1.e-6
def center(y,a):
    for sec in np.unique(a.sec):
        k=a.sec==sec
        y[k]-=np.average(y[k],weights=a.w[k])
    return y
@lru_cache(None)
def blank(t):
    a=orig(t)
    # Correct in bins on flattened signal. This preserves scatter and masks but
    # does not model any suppression/side lobes from flattening.
    return center(a.y+mdl(a,a.q.period,a.q.epoch),a)
def draw(t,method,seed):
    a=orig(t)
    rng=np.random.default_rng(seed)
    x=blank(t).copy();p=a.q.period;e=a.q.epoch
    if method=='observed':return a.y,p,e
    if method=='blank':return x,p,e
    for sec in np.unique(a.sec):
        k=a.sec==sec;tk=a.t[k]
        if method in ('wild','inject'):
            z=np.floor((tk-tk.min())/rng.uniform(.75,1.50)+rng.random()).astype('i4')
            x[k]*=rng.choice([-1.,1.],size=z.max()+1)[z]
        elif method in ('rotate','shift'):
            sw=np.sqrt(a.w[k])
            x[k]=np.roll(x[k]*sw,rng.integers(k.sum()))/sw
        else:raise ValueError(method)
    if method in ('inject','shift'):
        p=rng.uniform(max(p*.78,3.),min(42.,p*1.28));e=a.t.min()+rng.random()*p
        x-=mdl(a,p,e)
    return center(x,a),p,e
def rec(a,y,tab,p,e,seed,method,top=65):
    win=Window(a.t,y,a.w,a.sec)
    d=a.q.days*(p/a.q.period)**(1./3)
    mid=.5*(a.t.min()+a.t.max());tc=mid-delta(mid,p,e)
    inj=abs(delta(a.t,p,e))<.5*d
    cnt=np.rint((a.t[inj]-e)/p)
    ncy=np.unique(cnt,return_counts=True)[1]
    w0=win.assess(p,e,d)
    row=dict(method=method,seed=seed,period=p,epoch=e,dur=d,nexp=len(ncy),nfull=sum(ncy>=6),nsec=len(np.unique(a.sec[inj])),z0=w0['z'],local0=w0['local'])
    for sign,prefix,v in zip([1,-1],['d_','u_'],tab):
        j,i,h,z,dep=v[0]
        row.update({prefix+k:w for k,w in zip(['p','epoch','dur','snr','depth'],v[0])})
        el=win.assess(j,i,h,sign)
        for k in ('local','chi','nsec2','nomax','nosec','z'):row[prefix+k]=el.get(k,0)
        match=(abs(v[:,0]/p-1.)*np.ptp(a.t)<.50*d)&(abs(delta(tc,v[:,0],v[:,1]))<.5*d)
        row[prefix+'match']=int(np.argmax(match)+1)if match.any()else 0
        row[prefix+'match_snr']=float(v[np.argmax(match),3])if match.any()else 0.
        # BLS ranking, simultaneous support under local and leave-one-out tests.
        best=0.;at=0.
        for j,i,h,z,dep in v[:top]:
            if z<best:break
            c=win.assess(j,i,h,sign)
            if c.get('nsec2',0)<2 or c['nevt']<3 or c['chi']>=4. or c['red']>=3. or c['bp']>.60:continue
            score=min(z,c['z'],c['local']+.20,c['nomax']+2.80,c['nosec']+3.60)
            if score>best:best=score;at=j
        row[prefix+'score']=best;row[prefix+'where']=at
    return row
def experiment(t,seed,methods,ident):
    file=BS/f'{t}_{ident}_{seed}.parquet'
    if file.exists():return
    then=monotonic();a=orig(t)
    batch=[draw(t,k,seed+j)for j,k in enumerate(methods)]
    Y=np.column_stack([r[0] for r in batch])
    tab=many(a.t,Y,a.w,a.tau1)
    dt=monotonic()-then
    rows=[rec(a,y,tab[j],p,e,seed+j,methods[j])for j,(y,p,e)in enumerate(batch)]
    df=pd.DataFrame(rows)
    df['tic']=t
    df.to_parquet(file.with_suffix('.part'),index=False);file.with_suffix('.part').replace(file)
    print(t,ident,seed,len(batch),'kernel',round(dt,2),'total',round(monotonic()-then,2),np.round(df.loc[0,['d_p','d_snr','d_score','d_where']].astype(float).values,6),flush=True)
def test(t):
    a=orig(t)
    y=np.stack([draw(t,'wild',i)[0]for i in range(16)],axis=1)
    y[:,0]=a.y
    for n in (8,16,32):
        v=np.hstack([y,y])[:,:n];kern(n);ts=monotonic()
        b=many(a.t,v,a.w,a.tau1,nlim=2400)
        print(t,n,len(a.t),round(monotonic()-ts,4),b[0,0,0,:4],flush=True)
    z=many(a.t,y,a.w,a.tau1,plo=35.,phi=36.)
    for i in [0,2]:
        v=single(a.t,y[:,i],a.w,a.tau1,plo=35.,phi=36.,keep=65)
        for j,sign in enumerate([1,-1]):
            g=v[v.sign==sign]
            assert np.allclose(g.iloc[0].period,z[i,j,0,0])
            assert np.allclose(g.snr,z[i,j,:,3],rtol=.0001)
    print(t,'kernel agrees with single search',flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':test(J)
    else:
        start,end=map(int,sys.argv[1:3])
        for i in range(start,end):
            for t in map(int,sys.argv[3:]):
                method=(['observed','blank']+['wild','rotate']*5+['inject','shift']*2 if i==0 else ['wild','rotate','wild','rotate','wild','rotate','inject','shift']*2)
                experiment(t,631789+i*N,method,'mixed')

