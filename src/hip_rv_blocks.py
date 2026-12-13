"""Conditional velocity-score diagnostics for a transit-selected period and phase.
Only the time sampling and baseline model are conditioned on. The residual tests rely on
different exchangeability assumptions, and are NOT probabilities of planetary origin.
"""
from hip_rv import *
from scipy.stats import beta
import time
TARGET=(40.75339422428479,4275.91435228279)
SUB={'both':lambda a:a,'HIRES':lambda a:a[a.I==0],'ESPRESSO':lambda a:a[a.I==1],
     'early':lambda a:a[a.t<2300],'late':lambda a:a[a.t>=2300]}
def pieces(q,base='bc',extras=()):
    frame=dict(FR,L=TARGET)
    s,d=fit(q,base,extras,frame)
    X=d['x'];w=np.sqrt(d['w']);y=d['y']
    U,R=np.linalg.qr(X*w[:,None],mode='reduced')
    z=y*w;r=z-U@(U.T@z)
    h=rvwave(q.t.values,*TARGET)*w;h-=U@(U.T@h)
    norm=np.linalg.norm(h)
    sign=r@h/norm;k=sign/norm
    leverage=(U*U).sum(1)
    t=r/np.sqrt(1.-leverage)
    return dict(score=sign,K=k,se=1./norm,n=len(q),r=r,h=h/norm,U=U,w=w,t=t,leverage=leverage)
def iters(n,group=4096):
    for j in range(0,n,group):yield min(n-j,group),j
def signs(rng,s,n):
    exact=len(s)<=17
    if exact:n=2**len(s)
    parts=[]
    for sz,j in iters(n):
        if exact:
            B=((np.arange(j,j+sz,dtype='int64')[:,None]>>np.arange(len(s)))&1).astype(float)
        else:B=rng.integers(0,2,(sz,len(s)),dtype=np.int8).astype(float)
        parts.append(2.*(B@s)-np.sum(s))
    return np.hstack(parts),exact
def rotate(rng,g,q,z,n):
    k,ix=np.unique(g,return_inverse=True);t=q.t.values
    phase=2*np.pi*(t-TARGET[1])/TARGET[0]
    a=np.eye(len(k))[ix]
    B=np.c_[(-np.sin(phase)*z['w'])[:,None]*a,(-np.cos(phase)*z['w'])[:,None]*a]
    U=z['U'];B=B-U@(U.T@B)
    m=B.shape[1]//2
    b=np.r_[np.ones(m),np.zeros(m)]
    D=B.T@B;P=B.T@z['r']
    v=(b@P)/np.sqrt(b@D@b)
    assert np.isclose(z['score'],v)
    s=[]
    for sz,j in iters(n):
        x=rng.uniform(0.,2*np.pi,(sz,m))
        cs=np.c_[np.cos(x),np.sin(x)]
        s.append((cs@P)/np.sqrt(np.sum((cs@D)*cs,axis=1)))
    return np.hstack(s)
def shuffle(rng,g,z,n,circ=False):
    m=len(g)
    h=z['h'];r=z['t']
    groups=[np.flatnonzero(g==e) for e in np.unique(g)]
    parts=[]
    for sz,j in iters(n):
        v=np.zeros(sz)
        for row in groups:
            if circ:
                idx=(rng.integers(len(row),size=(sz,1))+np.arange(len(row)))%len(row)
            else:
                idx=np.argsort(rng.random((sz,len(row))),axis=1)
            v+=r[row[idx]]@h[row]
        parts.append(v)
    return np.hstack(parts)
def summary(x,z,kind,group,K,zero=0,exact=False,raw=None):
    test=z['score'];n=len(x);b=np.sum(x>=test-1.e-10)
    tail=b/n if exact else (1+b)/(1+n)
    q=np.quantile(x,[.001,.01,.5,.99,.999])
    return dict(kind=kind,group=group,n_draws=n,offset=zero,ngroups=K,exact=exact,extreme=b,tail=tail,
                std=np.std(x),avg=np.mean(x),lo001=q[0],lo01=q[1],median=q[2],hi99=q[3],hi999=q[4],
                lowMC=beta.ppf(.025,b+1,n-b+1) if not exact else np.nan,
                highMC=beta.ppf(.975,b+1,n-b+1) if not exact else np.nan,
                scaleHC2=raw)
def one(q,base,extras,seed,n):
    rng=np.random.default_rng(seed)
    z=pieces(q,base,extras)
    rows=[]
    for d in [1.,7.,20.,41.,90.,180.]:
        for j in range(6):
            g=np.floor((q.t.values+2457000.)/d+j/6.).astype('i8')
            k,ix=np.unique(g,return_inverse=True)
            s=np.bincount(ix,weights=z['t']*z['h'])
            x,ex=signs(rng,s,n)
            rows.append(summary(x,z,'sign',str(int(d))+'d',len(k),j/6.,ex,np.linalg.norm(s)))
    cols={'all':np.zeros(len(q)),'inst':q.inst.values,'year':q.year.values,'season':q.season.values}
    for lab,g in cols.items():
        k=len(np.unique(g))
        x=rotate(rng,g,q,z,n*2)
        rows.append(summary(x,z,'rotate',lab,k))
        if lab=='season' or lab=='inst':
            for timeorder in (True,False):
                x=shuffle(rng,g,z,n,timeorder)
                rows.append(summary(x,z,'cycle' if timeorder else 'permute',lab,k))
    for row in rows:
        row.update({k:z[k] for k in ['n','score','K','se']})
        row.update(max_leverage=max(z['leverage']),seed=seed)
    return rows
def run(n=65536,seed=1309126):
    a=data()
    rows=[];tic=time.monotonic();batches=0
    for tag,fn in SUB.items():
        q=fn(a).reset_index(drop=True)
        tests=[('bc',()),('bcs',())]
        if tag=='both':tests+=[('bc',('seasons',)),('bc',('shk','ha','bis','fwhm')),('bc',('shk20','ha','bis','fwhm'))]
        for base,extra in tests:
            vals=one(q,base,extra,seed+batches*311,n)
            batches+=1
            for row in vals:row.update(sample=tag,model='_'.join([base,*extra]))
            rows.extend(vals)
            print(tag,base,extra,'score',round(vals[0]['score'],3),'tested',len(rows),'sec',round(time.monotonic()-tic,1),flush=True)
    r=pd.DataFrame(rows)
    r.to_csv(OUT/'rv_resample.csv',index=False)
    x=r.groupby(['sample','model','kind','group'],sort=False).agg(n=('n','first'),score=('score','first'),K=('K','first'),se=('se','first'),min_groups=('ngroups','min'),max_groups=('ngroups','max'),std=('std','median'),med=('tail','median'),low=('tail','min'),high=('tail','max')).reset_index()
    x.to_csv(OUT/'rv_resample_summary.csv',index=False)
    print(x[(x['sample']=='both')&(x.model=='bc')].round(6).to_string(index=False))
if __name__=='__main__':run(*map(int,sys.argv[1:]))

