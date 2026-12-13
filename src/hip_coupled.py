"""Integrate a shared physical mass model over noise and initial orbit draws.
No multiplying odds from separate timing and Doppler checks. Per-draw orbital
state supplied by hip_joint_orbits; hyperparameter proposal in hip_coupled_cov.
"""
import numpy as np,pandas as pd,sys,time
from scipy.special import logsumexp,softmax,erf
from scipy.linalg import cholesky
from hip_coupled_cov import P as BANK,read,gram
from hip_joint_orbits import fetch,times,BASE,G,Mearth,Rsun
RES=BANK/'posterior';RES.mkdir(exist_ok=True)
def ess(w):return 1./(w@w)
def logmean(x,axis=0):return logsumexp(x,axis=axis)-np.log(x.shape[axis])
def wq(x,w):
    v=np.asarray(x)
    j=np.argsort(v)
    p=w[j]
    return np.interp([.025,.16,.5,.84,.975],np.cumsum(p)-p*.5,v[j])
def massobs(d,label):
    # Convert osculating mass to the nominal instantaneous Keplerian K.
    m=d[label+'_M'].to_numpy()*Mearth
    ms=d.Ms.to_numpy();r=d.Rs.to_numpy()
    k=d[label+'_k'].to_numpy();h=d[label+'_h'].to_numpy()
    e2=k*k+h*h
    ex,p,ratio,b,dur=BASE[label]
    a=np.cbrt(G*(m+ms)*(p/(2.*np.pi))**2)
    ci=b*r*Rsun*(1.+k)/a/(1.-e2)
    return np.sqrt((1.-ci**2)/(1.-e2))*m/(ms+m)*a*(2.*np.pi/p)*(149597870700./86400.)
def evaluate(v,m,nblock=8,verbose=False):
    assert len(m.parts)%nblock==0 and np.isfinite(v).all()
    # Preserve the full velocity vectors, no first-order or rank approximation.
    j=np.searchsorted(times(),m.t)
    assert np.all(np.asarray(times())[j]==m.t)
    vs=np.ascontiguousarray(v[:,:,j].reshape(-1,len(j)))
    n=len(vs)
    nper=len(m.parts)//nblock
    out=np.empty((nblock,n),dtype=float)
    t0=time.monotonic()
    weights=np.empty((len(m.parts),2))
    for block in range(nblock):
        z=np.empty((nper,n),dtype=float)
        for h in range(nper):
            i=block*nper+h
            a,b,delta,c=gram(m,i,check=h==0)
            am=vs@a
            z[h]=vs@b-.5*np.einsum('ij,ij->i',am,vs)-delta
            if h==0:
                assert np.isfinite(z[h]).all()
                # An independent likelihood with exactly this physical velocity.
                sel=np.array([0,3,n-1]);vsel=vs[sel]
                y=m.obs_vector[:,None].copy()-np.vstack((vsel.T,np.zeros((m.pad,len(sel)))))
                C0=c+m.free
                ref=-np.log(np.diag(cholesky(C0))).sum()-.5*m.obs_vector@np.linalg.solve(C0,m.obs_vector)
                obs=-np.log(np.diag(cholesky(c))).sum()-.5*np.sum(y*np.linalg.solve(c,y),axis=0)
                assert np.max(abs(obs-ref+m.parts[i,0]-z[h,sel]))<1.e-6
        out[block]=logmean(z)
        if verbose:print('block',block,'of',nblock,len(v),time.monotonic()-t0,flush=True)
    return out.reshape(nblock,len(v),2)
def prior(d,pname):
    mass=d.long_M.to_numpy()
    # Factor wrt the sampling prior, uniform on 0..30.
    if pname=='uniform':return np.zeros(len(d))
    s=float(pname[2:])
    return np.log(30.*np.sqrt(2./np.pi)/(s*erf(30./(np.sqrt(2.)*s))))-.5*(mass/s)**2
def summarize(d,v,label,test,seed,ns,case='bc',pname='uniform',zero='free'):
    # v has dimensions hyperparameter group x orbit x 0/1. 0 = no detectable mass.
    clock=d[['lt_b_massless','lt_b_massive']].to_numpy()+d[['lt_c_massless','lt_c_massive']].to_numpy()
    other=d[['lt_long_massless','lt_long_massive']].to_numpy()
    new0=other.copy()
    if zero=='linear':new0[:,0]=0.
    wt=np.repeat(d.ln_corr.to_numpy()[:,None],2,axis=1)
    wt[:,1]+=prior(d,pname)
    if case!='rv':wt+=clock
    if case=='all':wt+=new0
    if case.startswith('time'):v=np.zeros_like(v)
    lz=logmean(v)+wt
    base=logmean(lz)
    p0=softmax(lz[:,0]);p1=softmax(lz[:,1])
    lnR=base[1]-base[0]
    # Diagnostics across orbital Sobol scrambles and groups of hyperparameters.
    a=logmean(v+wt[None],axis=1)
    b=a[:,1]-a[:,0]
    rows=[]
    for x in d.seed.unique():
        m=d.seed.to_numpy()==x
        q=logmean(lz[m])
        rows.append([q[0],q[1],q[1]-q[0]])
    sc=np.array(rows)
    n=len(sc)
    row=dict(label=label,test=test,seed=seed,ns=ns,case=case,prior=pname,zero=zero,n=len(d),n_seeds=n,
        logBF=lnR,ln0=base[0],ln1=base[1],ess0=ess(p0),ess1=ess(p1),max0=p0.max(),max1=p1.max(),
        sd_noise=b.std(ddof=1)/np.sqrt(len(b)),sd_orbit=(sc[:,2].std(ddof=1)/np.sqrt(n)if n>1 else np.nan),
        min_orbit=sc[:,2].min(),max_orbit=sc[:,2].max())
    vals={'Mb':d.b_M,'Mc':d.c_M,'M':d.long_M,'K':massobs(d,'long'),'Mstar':d.Ms,'eb':np.hypot(d.b_h,d.b_k),
        'ec':np.hypot(d.c_h,d.c_k),'e':np.hypot(d.long_h,d.long_k),'shift3':d.future_3}
    if 'short_M' in d:vals['Ms']=d.short_M
    for name,x in vals.items():
        q=wq(x,p1)
        row.update({name:q[2],name+'_low':q[2]-q[1],name+'_high':q[3]-q[2],name+'_025':q[0],name+'_975':q[4]})
    return row,p0,p1
def one(label,test,seed=957113,n=768,partial=0,verbose=False):
    d,v=fetch(label,partial=bool(partial))
    if partial:d=d.iloc[:partial];v=v[:partial]
    file=RES/(label+'_'+test+'_'+str(seed)+'_'+str(n))
    tic=time.monotonic()
    if not partial and file.with_suffix('.npz').exists():
        with np.load(file.with_suffix('.npz'))as h:
            assert np.array_equal(h['seed'],d.seed.values) and np.array_equal(h['trial'],d.trial.values)
            w=h['w']
    else:
        m=read(test,seed=seed,n=n)
        w=evaluate(v,m,verbose=verbose)
        if not partial:
            temp=file.with_suffix('.tmp')
            with temp.open('wb')as f:np.savez_compressed(f,seed=d.seed.values,trial=d.trial.values,w=w.astype('f4'))
            temp.replace(file.with_suffix('.npz'))
    results=[]
    for clk,zero in [('rv','free'),('bc','free'),('all','free'),('all','linear'),('time','free')]:
        for prior0 in ['uniform','hn10','hn20']:
            row,p0,p1=summarize(d,w,label,test,seed,n,clk,prior0,zero)
            results.append(row)
            if clk=='bc' and prior0=='uniform':
                print('summary',label,test,n,len(d),'elapsed',round(time.monotonic()-tic,1),'logR,M,lo,hi,eff0,eff1,sdH,sdQ',
                     np.round([row[k]for k in ['logBF','M','M_low','M_high','ess0','ess1','sd_noise','sd_orbit']],4),flush=True)
    z=pd.DataFrame(results)
    if not partial:z.to_csv(file.with_suffix('.csv'),index=False)
    return z
def combine():
    x=pd.concat([pd.read_csv(p)for p in sorted(RES.glob('*.csv'))],ignore_index=True)
    x.to_csv(BANK/'joint_models.csv',index=False)
    print(x[(x['case']=='bc')&(x.prior=='uniform')][['label','test','ns','n','logBF','M','M_low','M_high','ess0','ess1','sd_noise','sd_orbit']].round(4).to_string(index=False))
if __name__=='__main__':
    import warnings
    for arg in sys.argv[1:]:
        if arg=='total':combine()
        else:
            name,test,*args=arg.split(':')
            one(name,test,*map(int,args),verbose=len(args)>2)
