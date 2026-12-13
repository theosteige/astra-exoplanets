"""Derived linear coefficients for the reference circular-orbit GP and a phase display.
Condition on the same quadrature draws as hip_rv_bayes. No GP realization is
subtracted from the observed phase data. This script is strictly for summaries.
"""
from hip_rv import *
from hip_physical import K_to_gm,GM_earth
from scipy.linalg import solve_triangular,cholesky
from scipy.special import ndtr
OUTFIG=OUT/'figdata'
def compute(base='bc',seed=182771):
    # Marginalize the instrument means and the planets by conditioning on each
    # sampled activity covariance. This algebra uses a weak signed K prior.
    a=data();t=a.t.to_numpy()
    names=list(base+'L')
    labels=['HIRES','ESPRESSO']+names
    I=a.I.to_numpy()
    x=np.column_stack([np.eye(2)[I],*[rvwave(t,*FR[k])for k in names]])
    y=a.y.to_numpy()
    Y=np.asfortranarray(np.column_stack([x,y]))
    pri=np.diag(1./np.array([50.,50.]+[5.]*len(names))**2)
    dh=t[:,None]-t
    sq=dh**2
    grid=pd.read_parquet(OUT/'rv_bayes'/f'gp_{base}.parquet')
    d0=grid.drop_duplicates(['jK','jV','amp','tau','P','gamma'])
    tile={}
    ii=np.diag_indices(len(a))
    for r in d0.itertuples():
        F=np.sin((np.pi/r.P)*dh)
        V=r.amp**2*np.exp(-.5/r.tau**2*sq-r.gamma*F*F)
        V[ii]+=a.err.values**2+np.where(I,r.jV**2,r.jK**2)
        Z=solve_triangular(cholesky(V,lower=True,check_finite=False),Y,lower=True,check_finite=False)
        F=Z.T@Z
        cov=np.linalg.inv(F[:-1,:-1]+pri)
        b=cov@F[:-1,-1]
        assert abs(b[-1]-r.mean)<1.e-7 and abs(np.sqrt(cov[-1,-1])-r.sd)<1.e-7
        tile[(r.jK,r.jV)]=np.r_[b,cov.ravel()]
    assert len(tile)==len(d0)
    T=np.stack([tile[(r.jK,r.jV)]for r in grid.itertuples()])
    med=T[:,:len(labels)]
    cov=T[:,len(labels):].reshape(len(T),len(labels),len(labels))
    # Conditional distributions for all parameters, including transit amplitude.
    rng=np.random.default_rng(seed)
    z=rng.normal(size=med.shape)
    draws=med+np.einsum('ijk,ik->ij',np.linalg.cholesky(cov),z)
    samples=pd.DataFrame(draws,columns=labels)
    ms=rng.normal(.838,.042,len(samples))
    for k in names:
        v=samples[k].values
        gm=K_to_gm(v,FR[k][0],0.,1.,ms)
        samples[f'Msin_{k}']=gm/GM_earth.value
    summary=[]
    for col,v in samples.items():
        l0,l1,m,h1,h0=np.quantile(v,[.025,.16,.5,.84,.975])
        summary.append(dict(base=base,variable=col,N=len(v),mean=v.mean(),std=v.std(),
                            q025=l0,q16=l1,med=m,q84=h1,q975=h0,pneg=(v<0.).mean()))
    summary=pd.DataFrame(summary)
    summary.to_csv(OUTFIG/('velocity_'+base+'.csv'),index=False)
    samples.corr().to_csv(OUTFIG/('velocity_'+base+'_corr.csv'))
    print(summary[['variable','med','q16','q84','pneg']].round(3).to_string(index=False),flush=True)
    # For plotting only, subtract the posterior mean zero points and velocity
    # from the other planets. Keep the stellar and instrumental residuals.
    p,e=FR['L']
    V=a[['inst','t','err','rv','zero','y','date','season']].copy()
    V['phase']=(t-e)/p-np.rint((t-e)/p)
    V['remove']=x[:,:-1]@med[:,:-1].mean(0)
    V['corrected']=y-V.remove
    V['jitter']=np.where(I,grid.jV.median(),grid.jK.median())
    V['sigma']=np.hypot(V['jitter'],V.err)
    V['drawing']=x[:,-1]*med[:,-1].mean()
    V.to_csv(OUTFIG/('velocity_'+base+'_phase.csv'),index=False)
    return summary
if __name__=='__main__':
    compute()
    compute('bcs')

