"""Real-image negative/positive source controls for TOI-2215.

Work in the component of each difference image orthogonal to a target-star
brightness change. Each frame may have arbitrary target-star variability.
Score separately along the displacement of each faint neighbor. Inject a
specified loss of light exactly through the linear per-pixel design. White
weights define the statistic, not the final uncertainty. Both block signs
at the observed times and off-time windows are used. No synthetic pixels
are introduced outside this calculation. Does not test unresolved blends.
"""
from tic425_pixels import *
from copy import copy
from dataclasses import dataclass
from scipy.stats import norm
D=HOME/'inject';D.mkdir(exist_ok=True)
def catalog():
    return list(stars().sort_values('r').head(6).itertuples())
def project(u,cat,cal='emp',inj='emp',trace=False):
    prep(u,'white')
    L=np.stack([at(u,*sep(u,r),cal=cal)for r in cat],1)
    J=L if cal==inj else np.stack([at(u,*sep(u,r),cal=inj)for r in cat],1)
    QL=u.Q@L
    C=L.T@QL
    R=QL[:,1:]-QL[:,:1]*C[:1,1:]/C[0,0]
    F=(R*L[:,1:]).sum(0)
    assert np.max(abs(R.T@L[:,0]))<1.e-11
    # columns with statistics from target then five neighbors
    b=u.f@QL; A=u.f@R
    W=np.c_[C[0],np.r_[0.,F],b,np.r_[0.,A],J.T@QL,J.T@R]
    if trace:
        t,res,X,H,ii=u.trace
        np.testing.assert_allclose(H[-1]@X[:,-1],1.,atol=1.e-7)
        return W,(t,res@R,res@QL)
    return W
def actual(mode='motion'):
    ms=models()
    us=[]
    for s in SECS+[13]:
        obs=frame(s,True)
        for k,i,tc in events(s):
            if k:continue
            u=visit(T,s,k,i,ms,mode,True,obs)
            if u is not None:us.append(u)
    return us
def library(mode,n=768):
    """Sample once on a regular grid and reject windows intersecting real trial dips.
    Keep the other two signals in the fit. Reuse these windows to form
    randomly aligned sets, enforcing separation within each sector.
    """
    cat=catalog();ms=models();ms[0]=copy(ms[0])
    m=ms[0];first=m.epoch
    for s in SECS:
        dest=D/f'grid_{s}_{mode}_{n}.npz'
        if dest.exists():continue
        obs=frame(s,True)
        f,r,ok=obs
        grid=np.linspace(f.t[ok].min(),f.t[ok].max(),n)
        grid=grid[abs(delta(grid,m.period,first))>3.8*m.days]
        W=[];times=[];info=[]
        for tc in grid:
            m.epoch=float(tc)
            u=visit(T,s,0,0,ms,mode,False,obs)
            if u is None or u.meta['fraction']<.74:continue
            W.append(project(u,cat))
            times.append(tc);info.append([u.meta['n'],u.meta['fraction'],u.meta['overlap']])
        np.savez_compressed(dest,w=np.array(W),t=times,meta=info)
        print(mode,s,len(W),flush=True)
def placebo(us,H,rng,mode,n,draws):
    z=np.zeros((draws,*H.shape[1:]))
    for s in sorted({u.s for u in us}):
        grid=np.load(D/f'grid_{s}_{mode}_{n}.npz')
        t=grid['t'];g=grid['w']
        prev=None
        for u,h in zip(us,H):
            if u.s!=s:continue
            # use close effective leverage in the target and directional contrasts
            ratio=g[:,1:,1]/h[None,1:,1]
            match=np.all((ratio>.75)&(ratio<1.33),axis=1)
            if sum(match)<20:match=np.all((ratio>.4)&(ratio<2.5),axis=1)
            if sum(match)<4:raise ValueError((s,u.tc,np.percentile(ratio[:,0],[0,10,90,100])))
            pool=np.flatnonzero(match)
            j=rng.choice(pool,draws)
            if prev is not None:
                for k in range(300):
                    avoid=abs(t[j]-prev)<3.
                    if not avoid.any():break
                    j[avoid]=rng.choice(pool,avoid.sum())
                else:raise ValueError('inadequate separation')
            prev=t[j];z+=g[j]
    return z
def wild(tr,H,rng,minutes,draws):
    t=np.concatenate([w[0]for w in tr])
    score=np.concatenate([np.c_[w[1],w[2]]for w in tr])
    z=np.tile(H.sum(0),(draws,1,1))
    for r,inds in enumerate(np.array_split(np.arange(draws),16)):
        g=np.floor((1440./minutes)*t+(r+.5)/16.)
        un,id=np.unique(g,return_inverse=True)
        S=np.zeros((len(un),score.shape[1]));np.add.at(S,id,score)
        y=rng.choice([-1.,1.],(len(inds),len(un)))@S
        z[inds,1:,3]=y[:,:len(H[0])-1]
        z[inds,:,2]=y[:,len(H[0])-1:]
    return z
def assess(q,h,d0,tag):
    n=len(h)
    for j in range(1,n):
        # match the apparent target flux lost in the neighbors case
        d=d0*h[0,0]/h[j,0]
        # compare direct target vs off-target with depth shared across visits
        b=h[[0,j],2];F=h[[0,j],0]*0+np.array([h[0,0],h[j,1]])
        a=h[j,3]/np.sqrt(h[j,1])
        obs=q[:,j,3]/np.sqrt(q[:,j,1])
        p0=obs+d0*q[:,0,4+n+j-1]/np.sqrt(q[:,j,1])
        p1=obs+d*q[:,j,4+n+j-1]/np.sqrt(q[:,j,1])
        o=dict(**tag,j=j,dep=d0,inj_depth=d,z=a,expected=d*h[j,1]**.5,ctrl=len(q),
          null=np.mean(p0),sigma=np.std(p0),z0lo=np.quantile(p0,.025),z0hi=np.quantile(p0,.975),
          inj=np.mean(p1),sig_inj=np.std(p1),z1lo=np.quantile(p1,.025),z1hi=np.quantile(p1,.975),
          fail0=np.mean(p0>d*h[j,1]**.5/2.),fail1=np.mean(p1<d*h[j,1]**.5/2.),
          stronger=np.sum(p1<=a),tail=np.mean(p1<=a),gauss_tail=norm.cdf((a-p1.mean())/p1.std()))
        yield o
def run(mode='motion',n=768,N=32768):
    cat=catalog();us=actual(mode)
    pd.DataFrame([r._asdict()for r in cat]).to_csv(D/'stars.csv',index=False)
    rng=np.random.default_rng(425561347)
    rows=[]
    library(mode,n)
    for cal,inj in [('emp','emp'),('emp','lib'),('lib','emp')]:
        x=[project(u,cat,cal,inj,True)for u in us]
        for sel,ss in [('all',SECS+[13]),('spoc',SECS),('omit94',[13,27,67,92]),('clean',[27,67,92])]:
            keep=[j for j,u in enumerate(us)if u.s in ss]
            uv=[us[j]for j in keep]
            H=np.stack([x[j][0]for j in keep]);tr=[x[j][1]for j in keep]
            h=H.sum(0)
            for m in [24,96,192,0]:
                if m==0:
                    if 13 in ss or cal!=inj:continue
                    q=placebo(uv,H,rng,mode,n,N)
                else:q=wild(tr,H,rng,m,N)
                for d0 in [h[0,2]/h[0,0],950.,1250.]:
                    tag=dict(sel=sel,cal=cal,injcal=inj,minutes=m,nvis=len(uv),fitted=d0 not in (950.,1250.))
                    rows+=list(assess(q,h,d0,tag))
            print(mode,cal,inj,sel,round(h[0,2]/h[0,0],2),flush=True)
    a=pd.DataFrame(rows);a.to_csv(D/f'summary_{mode}.csv',index=False)
    print(a.query('fitted and cal==injcal and j<=2 and (minutes==96 or minutes==0)')['sel minutes j dep z expected sigma fail0 fail1 tail'.split()].round(5).to_string(index=False))
if __name__=='__main__':
    for mode in sys.argv[1:]:run(mode)
