"""Measure astrometric precision from the same sectors out of transit.

Recreate each event's sample pattern at different times, omit all protected
signals, and fit the same baseline to the difference image. Use many shifts
to sample the error distribution, not as independent observations.
"""
from multi_spatial import *
from astropy.io import fits
from scipy.special import logsumexp
from scipy.stats import chi2
import zipfile,io,copy
from httpdata import document
from scipy.optimize import minimize
SC=SP/'controls';SC.mkdir(exist_ok=True)
@lru_cache(None)
def fficontrol(t,s):
    m=json.loads(ps.sub(t,s,'ffi').with_suffix('.json').read_bytes())
    f=CONTROL/f'{t}_{s}_ffi.zip'
    b=document(m['url'],f,lambda v:v.startswith(b'PK'))
    with zipfile.ZipFile(io.BytesIO(b))as a:
        name,=a.namelist()
        z=a.read(name)
    with fits.open(io.BytesIO(z))as h:
        a=h[1].data
        time=a['TIME'].astype(float)
        v=a['FLUX'].astype(float);dx=h[1].header['TIMEDEL']
        ok=(a['QUALITY']==0)&np.isfinite(time)
        yy,xx=np.indices(v[0].shape)
        sky=np.nanmedian(v[:,np.hypot(xx-m['xc'],yy-m['yc'])>5.],axis=1)
        test=data(t,s,'ffi')
        jj=np.searchsorted(time,test.t)
        assert np.allclose(test.f,v[jj].reshape(len(jj),-1),equal_nan=True)
        return SimpleNamespace(t=time,f=v.reshape(len(time),-1),ok=ok,dt=dx,sky=sky,pos=np.zeros((len(time),0)))
def match(u,c,mode='motion',maxn=240):
    t,s,k=u.t,u.s,u.k
    key=SC/f'{t}_{s}_{u.meta["cycle"]}_{mode}.npz'
    if key.exists():
        with np.load(key)as z:
            assert np.array_equal(u.mask,z['mask'])
            return z['p'],z['dates']
    q=gather(t,s,k,u.tc,c,mode)
    raw=data(t,s,k,True)if k=='tp'else fficontrol(t,s)
    time=raw.t;dt=raw.dt
    w=raw.ok&np.isfinite(time)&~block(t,time,1.65)&(abs(delta(time,c.period,c.epoch))>.78*c.days)
    w&=np.isfinite(raw.f[:,u.mask]).all(1)&np.isfinite(raw.sky)
    # Attempt evenly spaced shifts, excluding intervals with a large deficit
    # of in-transit exposure or too few baseline measurements. Each interval
    # has the observed gaps and masks imposed before additional losses.
    xx=q.x;low=xx.min();high=xx.max()
    sk=np.linspace(np.nanmin(time)-low,np.nanmax(time)-high,maxn+2)[1:-1]
    rows=[];pts=[]
    ii=np.argsort(xx);xx=xx[ii]
    a=raw.f[:,u.mask].astype(float)
    a-=np.nanmedian(a[w],axis=0)
    for tc in sk:
        ii=np.flatnonzero(w&(time>=tc+low-.3*dt)&(time<tc+high+.3*dt))
        if len(ii)<.73*len(q.x)*q.a.dt/dt or len(ii)<13:continue
        x=time[ii]-tc
        h=np.searchsorted(xx,x).clip(1,len(xx)-1)
        v=np.minimum(abs(xx[h]-x),abs(xx[h-1]-x))<.83*max(q.a.dt,dt)
        ii=ii[v];x=x[v]
        if len(ii)<.70*q.n*q.a.dt/dt:continue
        g=templ(c,x,dt);ins=g>0.
        if np.sum(g)*dt<.76*q.g.sum()*q.a.dt or ins.sum()<2 or sum(~ins)<7:continue
        X=basis(x,degree=2 if mode in ['quad','curve']else 1)
        if mode!='raw' and k=='tp':
            z=raw.pos[ii]
            X=np.c_[X,z-z.mean(0)]
        if mode in ['curve','sky']:
            b=raw.sky[ii];X=np.c_[X,b-b.mean()]
        l=np.linalg.pinv(np.c_[X,-g],rcond=1.e-8)[-1]
        ratio=np.linalg.norm(l)/np.linalg.norm(q.H[-1])*np.sqrt(q.a.dt/dt)
        if not .32<ratio<2.5:continue
        p=(l@a[ii])*(1.e6/u.r.f)/ratio
        rows.append(p);pts.append(tc)
    if len(rows)<20:raise ValueError((t,s,k,len(rows)))
    p=np.stack(rows);pts=np.array(pts)
    np.savez_compressed(key,p=p,dates=pts,mask=u.mask)
    return p,pts
def prepall(t,mode='motion',how='empirical',maxn=240,verbose=False):
    c=cand(t)
    ff=subset(t,mode)
    for u in ff:
        z,dates=match(u,c,mode,maxn)
        u.control=z;u.dates=dates
        if how=='empirical':
            # Robust covariance only. Keep the tails for empirical calibration.
            m=np.median(z,axis=0);e=np.maximum(np.sqrt(np.diag(u.W)),1.4826*np.median(abs(z-m),axis=0))
            an=np.sqrt(np.mean(((z-m)/e)**2,axis=1))
            wt=np.minimum(1.,2./an)**2
            zz=z-np.average(z,axis=0,weights=wt)
            cov=(zz.T*wt)@zz/wt.sum()
            # Include a diagonal noise contribution to stabilize the covariance.
            u.C=cov;u.L=cov
            prep(u,'frame')
        else:prep(u,how)
        if verbose:
            zc=(-u.Qf)@u.emp
            logs=stat([u])
            print(t,u.s,len(z),round(logs['dep'],1),round(logs['err'],1),
                  round(np.std(z@u.Q@u.emp)*logs['err']**2,1),flush=True)
    return ff
def source_list(t,f):
    a=catalogs(t);v=[]
    for r in a:
        if r['r']>35 and r['id']!='TIC-10001075348':continue
        if r['mag']>star(t).mag+9.5:continue
        ee,nn=cat_offsets(f,r)
        v.append(dict(**r,e=ee,n=nn))
    return v
def scoresim(t,ff,test,n=12000,seed=863311,cal='emp'):
    c=cand(t)
    rng=np.random.default_rng(seed)
    data=[];obs=[];estimate=fitpos(ff,cal)
    for u in ff:
        j=rng.integers(len(u.control),size=n)
        data.append(u.control[j])
    # Signed phase projection of each control for each fixed spatial hypothesis.
    Z=[];O=[];H=[];p0=[]
    for r in test:
        prior=0;noise=0;norm=0;points=[]
        for j,u in enumerate(ff):
            p=at(u,r['e'][j],r['n'][j],cal)
            v=u.Q@p
            prior+=u.f@v
            noise+=data[j]@v
            norm+=p@v
            points.append(p)
        Z.append(noise);O.append(prior);H.append(norm);p0.append(points)
    O=np.asarray(O);Z=np.asarray(Z);H=np.asarray(H)
    dhat=O/H
    D=np.sqrt(H);Q=O/D
    sig=np.std(Z/D[:,None],axis=1)
    target_sim=Z+np.array([sum(b@u.Q@a for a,b,u in zip(p0[0],p0[j],ff))for j in range(len(test))])[:,None]*dhat[0]
    target_score=.5*(target_sim.clip(0.)/D[:,None])**2
    ll=.5*Q.clip(0.)**2
    rows=[]
    for j,r in enumerate(test):
        simulated=Z[[0,j]]+np.array([sum(b@u.Q@a for a,b,u in zip(p0[j],p0[k],ff))for k in [0,j]])[:,None]*dhat[j]
        score=.5*(simulated.clip(0.)/D[[0,j],None])**2
        v=ll[0]-ll[j]
        # Signed spatial competition. Also show the probability of a
        # particular result given the other source injected.
        d=target_score[0]-target_score[j]
        g=score[0]-score[1]
        rows.append(dict(tic=t,id=r['id'],ID=r.get('ID'),mag=r['mag'],r=r['r'],dlog=v,e=np.median(r['e']),n=np.median(r['n']),depth=dhat[j],
            nominal=1/D[j],control_rms=sig[j]/D[j],control_mad=robust(Z[j]/H[j]),z=Q[j],sigma_ratio=sig[j],
            target_tail=(1+(d<=v).sum())/(len(d)+1),other_tail=(1+(g>=v).sum())/(len(g)+1),
            expect_target=np.median(d),expect_other=np.median(g)))
    # Local linear approximation to centroid dispersion; finite steps in
    # arcseconds. Refit the common depth nuisance for the location uncertainty.
    M=np.zeros((3,3));A=np.zeros((3,n));x=np.zeros(3)
    for i,u in enumerate(ff):
        q=.22
        H=np.array([at(u,0.,0.,cal), (at(u,q,0.,cal)-at(u,-q,0.,cal))/(2*q),(at(u,0.,q,cal)-at(u,0.,-q,cal))/(2*q)])
        M+=H@u.Q@H.T
        A+=(H@u.Q)@data[i].T;x+=H@u.Qf
    V=np.linalg.inv(M)
    p=V@x
    draws=V@A
    dp=draws[1:]/max(1.,p[0])
    a=np.cov(dp)
    r0=np.array([estimate['east'],estimate['north']])
    def quad(r):return np.sum(r*(np.linalg.solve(a,r)),axis=0)
    v=quad(r0)
    diag=dict(tic=t,**estimate,e0=p[1]/max(p[0],1.),n0=p[2]/max(p[0],1.),rms_e=np.std(dp[0]),rms_n=np.std(dp[1]),
       en_cov=a[0,1],o2=v,emp_p=(1+sum(quad(dp)>=v))/(n+1),med_e=np.median(dp[0]),med_n=np.median(dp[1]))
    return rows,diag
def calc(t,mode,how):
    f=prepall(t,mode,how,verbose=how=='empirical')
    test=source_list(t,f)
    r,diag=scoresim(t,f,test)
    print('position',t,mode,how,*np.round([diag[k] for k in ['east','north','rms_e','rms_n','emp_p','dep','err']],3),flush=True)
    print(pd.DataFrame(r).nsmallest(3,'dlog')[['id','r','depth','control_rms','dlog','target_tail','other_tail']].round(4).to_string(index=False),flush=True)
    return pd.DataFrame(r).assign(mode=mode,how=how),dict(diag,mode=mode,how=how)
if __name__=='__main__':
    for ts in sys.argv[1:]:
        t=int(ts);rs=[];ds=[]
        for mode,how in [('motion','empirical'),('motion','mix'),('sky','empirical'),('quad','empirical'),('curve','empirical'),('raw','empirical')]:
            try:
                r,d=calc(t,mode,how);rs.append(r);ds.append(d)
                pd.concat(rs,ignore_index=True).to_csv(SP/f'{t}_comparison.csv',index=False)
                pd.DataFrame(ds).to_csv(SP/f'{t}_precision.csv',index=False)
            except Exception:traceback.print_exc(limit=4);break
