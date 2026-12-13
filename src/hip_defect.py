"""Local predictive checks against deliberate, favorably timed discontinuities.

For each visit forecast a limb-darkened transit using only the other visits
(conditional on the selected peak). All hypotheses receive a fresh, equally
flexible red-noise and trend fit. Amplitudes marginalized analytically.
"""
from hip_predict import *
from hip_auxlikelihood import projector
from scipy.special import log_ndtr
from types import SimpleNamespace
import json,time,sys
DST=OUT/'defects';DST.mkdir(exist_ok=True)
SCALES=np.array([300.,1000.,3000.])
def data(sec,mode,degree):
    src=mode if mode in ['hybrid','fast','qlp'] else 'hybrid'
    q,s,train=inputs(sec,src,degree,high=(sec==97))
    if mode in ['image','peers','rawffi']:
        from hip_ffi_fit import make
        if mode=='peers':h=make('column','pld25','peers')
        elif mode=='rawffi':h=make('column','ap2','raw')
        else:h=make()
        v=next(v for v in h.w.o.s if v.sec==sec)
        z=v.t-np.mean(v.t)
        s=SimpleNamespace(sec=sec,t=v.t,x=z,y=v.y,err=np.sqrt(v.s2),n=len(v.t),exptime=v.exptime,
            X=np.column_stack([z**j for j in range(degree+1)]),ap=mode,cycle=v.cy)
    exp=getattr(s,'exptime',1./720.)
    if 'qlp' in s.ap:exp=200./86400.
    t0=q.time.median()
    x=(s.t-t0)*24.
    i=np.flatnonzero(np.diff(x)>.75)
    # Give the boundary-anchored alternatives the most useful gap within each visit.
    starts=np.r_[0,i+1];ends=np.r_[i,s.n-1]
    L=starts[np.argmin(abs(x[starts]+3.))]
    R=ends[np.argmin(abs(x[ends]-3.))]
    gap=L if abs(x[L]+3.)<abs(x[R]-3.) else R
    direction=1. if gap==L else -1.
    g=(x-x[gap])*direction
    assert np.all(s.err>0.) and s.n>35 and np.all(np.diff(x)>0.)
    args=dict(sec=sec,mode=mode,degree=degree,visit=s.ap,train=train,n=s.n,cen=t0,exp=exp,
           gap_hr=float(x[gap]),gap_sign=int(direction),first=x.min(),last=x.max())
    return q,s,x,g,args
NAMES=['shape','fall','rise','box','ramp','sudden','gaussian','gap_decay','gap_flat','matched_box','close_box','scan_step','gap_tilt']
def one(s,x,g,expos,pars,pt,out=None):
    # Parameters and times in hours except planet clock in days.
    p,k,b,d,u,v,tc=pars
    planet=transit(s.t-tc,p,k,b,d,u,v,exp=expos,n=5)
    # Central depth differs slightly from k^2. Normalize it to agree with
    # the amplitude convention for the other templates.
    A=abs(transit(np.array([0.]),p,k,b,d,u,v,n=1)[0])
    ll=-3.+3.*(pt[0]-.5)
    rr=3.+3.*(pt[1]-.5)
    T=.75*pt[2]+1.e-8;W=.75*pt[3]+1.e-8
    tau=(5./60.)*np.exp(np.log(12.*60./5.)*pt[4])
    ga=.2*np.exp(np.log(24.)*pt[2]);gb=.2*np.exp(np.log(24.)*pt[3])
    center=(pt[5]-.5)*3.
    h=.5*24.*expos
    def rise(x):return np.clip(.5+.5/h*x,0.,1.)
    # Integrated step, integrated ramp when ingress is comparable to an exposure.
    def linear(q,width):
        w=np.abs(q)
        t0=abs(.5*width-h);t1=.5*width+h
        v=np.where(w<t0,.5-w/max(width,2.*h),
            np.square(np.maximum(t1-w,0.))/(4.*h*width))
        return np.where(q<0.,v,1.-v)
    a=rise(x-ll);r=rise(rr-x)
    hh=12.*d
    c=(tc-pt[7])*24.
    y=.25
    shapeT=np.column_stack([planet/A,-a,-r,-a*r,-linear(x-ll,T)*linear(rr-x,W),
        -a*np.exp(-np.maximum(x-ll,0.)/tau),
        -np.exp(-.5*((x-center)/np.where(x<center,ga,gb))**2),
        -(g>=-1.e-7).astype(float)*np.exp(-np.maximum(g,0.)/tau),
        -(g>=-1.e-7).astype(float)*linear(1.+9.*pt[5]-g,T),
        -rise(hh-np.abs(x-c)),
        -rise(x+3.-(pt[0]-.5)*2.*y)*rise(3.-x+(pt[1]-.5)*2.*y),
        (1. if pt[0]<.5 else -1.)*rise(x-(x[0]+pt[6]*(x[-1]-x[0]))),
        -(g>=-1.e-7).astype(float)*np.maximum(1.-g/(1.+11.*pt[5]),0.)])
    if out is not None:out[:]=shapeT
    return shapeT,A
def marginal(obs,mod,amps=SCALES):
    # Solve ∫ p(y | a M) HalfNormal(a;s) da, relative to y | 0.
    b=obs@mod
    q=np.sum(mod*mod,axis=0)
    w=q[:,None]+1./amps[None,:]**2
    z=b[:,None]/np.sqrt(w)
    return (.5*z*z+log_ndtr(z)+np.log(2.)-.5*np.log1p(q[:,None]*amps[None,:]**2)),b,q
def evaluation(s,x,g,meta,draw,pt,specific=False):
    amp,rho,lnerr=pt[-3:]
    z,app=projector(s.x,s.X,s.err*np.exp(lnerr),amp,rho)
    M,A=one(s,x,g,meta['exp'],draw,pt)
    v=app(np.column_stack([s.y,M]))
    obs=v[:,0];mod=v[:,1:]
    ref=z-.5*(obs@obs)
    score,b,q=marginal(obs,mod)
    pred=A*b[0]-.5*A*A*q[0]
    if specific:
        # Independently verify all kernels, signs and normalizations against
        # the GP Cholesky likelihood used in the original predictions.
        import scipy.integrate as si
        from scipy.stats import halfnorm
        vals=np.array([z-.5*sum((obs-mod[:,0]*a)**2) for a in [0.,A]])
        np.testing.assert_allclose(vals,[ref,ref+pred],rtol=2e-10)
        if meta['exp']==1./720.:
            alt=likelihood(s,*draw,lnerr,amp,rho,explicit=True)
            assert np.max(abs(alt-vals))<.1,(alt,vals)
        for i in range(M.shape[1]):
            val=si.quad(lambda w:np.exp(w*b[i]-.5*w*w*q[i]-score[i,1])*halfnorm.pdf(w,scale=1000.),0,14000.,points=np.arange(100.,3001.,150.),epsrel=1.e-7)[0]
            assert abs(val-1.)<1.e-6,(val,i)
        print('test',meta['sec'],meta['mode'],meta['n'],meta['gap_hr'],np.round(amp,2),'predict',round(pred,3),flush=True)
    return np.r_[ref,ref+pred,ref+score.ravel()]
def run(sec,mode='hybrid',degree=1,seed=800720,power=13,reps=4,check=False):
    t=time.monotonic()
    dest=DST/f'{mode}_{sec}_{degree}_{seed}_{power}_{reps}.csv'
    if dest.exists() and not check:return
    q,s,x,g,m=data(sec,mode,degree)
    pars=q[['p','k','impact','dur','u','v','time']].to_numpy()
    cols=[('noise',0.),('pred',0.)]+[(name,a)for name in NAMES for a in SCALES]
    tab=[]
    for j in range(reps):
        pt=qmc.Sobol(12,scramble=True,seed=seed+j).random_base2(power)
        # Independent sample from the predictive distribution under the
        # other-visit posterior, shuffled before uniform inversion.
        idx=np.floor(pt[:,8]*len(q)).astype(int)
        idx=np.random.default_rng(seed+j+23602).permutation(len(q))[idx]
        pt[:,7]=m['cen']
        pt[:,-3]=np.exp(trunc(pt[:,-3],np.log(75.),1.35,-2.,8.))
        pt[:,-2]=np.exp(np.log(.0125)*(1.-pt[:,-2]))
        pt[:,-1]=trunc(pt[:,-1],0.,.15,-.75,.75)
        a=np.array([evaluation(s,x,g,m,pars[i],p,check and j==0 and k==0) for k,(i,p) in enumerate(zip(idx,pt))])
        assert np.isfinite(a).all()
        ls=logsumexp(a,axis=0)-np.log(len(a))
        w=softmax(a,axis=0)
        for k,(model,scale) in enumerate(cols):
            tab.append(dict(**m,base=seed,seed=seed+j,npt=2**power,model=model,scale=scale,logZ=ls[k],peak=a[:,k].max(),
                vsnoise=ls[k]-ls[0],vspred=ls[k]-ls[1],ess=1./(w[:,k]@w[:,k]),maxwt=w[:,k].max()))
        selection=np.argsort(ls[2:])[::-1][0]+2
        print('rep',sec,mode,degree,j,round(ls[1]-ls[0],2),cols[selection],round(ls[selection]-ls[1],3),round(time.monotonic()-t,1),flush=True)
    if not check:pd.DataFrame(tab).to_csv(dest,index=False)
def combine():
    d=pd.concat([pd.read_csv(p)for p in DST.glob('*_*.csv') if p.name.split('_')[1].isdigit()],ignore_index=True)
    assert not d.duplicated(['sec','mode','degree','seed','scale','model']).any()
    rows=[]
    for (sec,mode,degree),sub in d.groupby(['sec','mode','degree']):
        vals={}
        for (model,scale),f in sub.groupby(['model','scale']):
            w=softmax(f.logZ+np.log(f.npt))
            vals[model,scale]=dict(sec=sec,mode=mode,degree=degree,model=model,scale=scale,
              p=len(f),n=f.npt.sum(),logZ=logsumexp(np.log(f.npt)+f.logZ)-np.log(f.npt.sum()),
              lo=f.vspred.min(),hi=f.vspred.max(),sem=f.vspred.std()/np.sqrt(len(f)),
              eff=1./np.sum(w**2/f.ess),maxwt=(w*f.maxwt).max())
        a=vals['noise',0]['logZ'];b=vals['pred',0]['logZ']
        for r in vals.values():rows.append(dict(**r,vsnoise=r['logZ']-a,vspred=r['logZ']-b))
    f=pd.DataFrame(rows).sort_values(['sec','mode','degree','vspred'],ascending=[True,True,True,False])
    f.to_csv(DST/'summary.csv',index=False)
    l=f[(f.scale.isin([0.,1000.]))&(f.degree==1)&(f['mode']=='hybrid')]
    print(l.pivot(index='model',columns='sec',values='vspred').round(3))
    return f
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a=='total':combine();continue
        mode,sec,deg,seed,p,n=a.split(':')
        for j,s in enumerate([30,97,107,108] if sec=='all' else [int(sec)]):
            run(s,mode,int(deg),int(seed)+1000*j,int(p),int(n),int(p)<9)

