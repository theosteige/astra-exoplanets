"""Internal recovery test of the bright-versus-faint source comparison.

Estimate sector-specific correlations over the field, including the observed
activity, baseline error and pointing excursions, at other times in the same
sectors. These densely placed control windows overlap. Do NOT attach binomial
errors for independently sampled injections to any resulting fractions.
"""
from tic197_location import *
from scipy.linalg import cholesky
from scipy.special import logsumexp
MODELS=dict(primary={'cov':'outside'},outsidequad={'cov':'outside','mode':'quad'},outsidehigh={'cov':'outsidehigh'},
         short={'cov':'outside','span':.38},raw={'cov':'outside','mode':'raw'},pure={'cov':'outside','pure':True},
         plane={'cov':'outside','plane':True},mix={},cons={'cov':'conservative'},unweighted={'cov':'white'},
         cross={'cov':'outside','mode':'cross'},faint={'cov':'outside','dm':.25},bright={'cov':'outside','dm':-.25},
         radius={'cov':'outside','radius':3.},altern={'cov':'outside','mode':'quad','span':.36,'plane':True,'pure':True})
# Estimate two amplitudes, total and difference in units of A ppm, and
# compare errors with the scatter of total and difference outside transit.
def outrow(f):
    a,b=f.stars[:2]; Q=np.array([.5*(a+b),.5*(a-b)])
    Z=Q@f.W
    C=np.linalg.inv(Z@Q.T)
    L=cholesky(C,lower=True)
    K=np.linalg.solve(L,C@Z)
    V=K@f.loss
    U=K@f.stars[:2].T
    U0=K@f.prf(*f.ab[:2].T,exact=True).T
    return dict(sec=f.sec,t=f.tc,n=f.n,len=np.sum(f.g**2),d=(L@V)[0],diff=(L@V)[1],sd=L[0,0],se=np.linalg.norm(L[1]),
                v0=V[0],v1=V[1],a0=U[0,0],a1=U[1,0],b0=U[0,1],b1=U[1,1],
                pa0=U0[0,0],pa1=U0[1,0],pb0=U0[0,1],pb1=U0[1,1])
def controls(tag,step=.074):
    kw=MODELS[tag]
    print('begin',tag,kw,flush=True)
    rows=[]
    for s in SECS:
        a=data(s)
        t=a.t[np.isfinite(a.t)]
        f=image(s,**kw)
        rows.append(dict(real=1,**outrow(f)))
        for tc in np.arange(t.min()+.23,t.max()-.23,step):
            if abs(tc-a.tc)<max(.67,kw.get('span',.65)+.095):continue
            h=image(s,tc=tc,**kw)
            if h is None:continue
            rows.append(dict(real=0,**outrow(h)))
    v=pd.DataFrame(rows);v.to_parquet(DIR/f'control_{tag}.parquet',index=False)
    return v
def calibrate(x,robust):
    # Keep heavy tails in the simulation even if the fitted covariance
    # downweights isolated outliers. Optionally use untrimmed second moments.
    x0=x.copy()
    for j in range(6 if robust else 1):
        C=x0.T@x0/len(x0)
        if robust:
            r2=(x*np.linalg.solve(C,x.T).T).sum(1)
            x0=x*np.minimum(1.,2.75/np.sqrt(r2))[:,None]
    return np.linalg.inv(C)
def bf(x,v):
    # score half-delta chi2, with a shared nonnegative amplitude
    c=np.maximum(0.,(x*v).sum(axis=(-2,-1)))
    g=(v*v).sum(axis=(-2,-1))
    return .5*c*c/g,c/g,1./np.sqrt(g)
def evalraw(tag,v,secs=SECS,ns=30000,seed=83811,robust=True,amp=1700.,exact=False,selection='full'):
    rng=np.random.default_rng(seed);f=[];diag=[]
    for s in secs:
        z=v[v.sec==s]
        x=z[z.real>0];w=z[z.real==0]
        if selection=='match':
            # Nearest 55 percent by sensitivity, for a subset with matched motion/exposure
            r=np.linalg.norm(np.log(w[['sd','se','len']].to_numpy()/x[['sd','se','len']].to_numpy()),axis=1)
            w=w[r<=np.quantile(r,.55)]
        arr=w[['v0','v1']].to_numpy()
        P=calibrate(arr,robust)
        L=cholesky(P,lower=True)
        V=x[['v0','v1']].to_numpy()@L
        ctr=arr@L
        A=x[['a0','a1']].to_numpy()@L;B=x[['b0','b1']].to_numpy()@L
        Ai=x[['pa0','pa1']].to_numpy()@L;Bi=x[['pb0','pb1']].to_numpy()@L
        noise=ctr[rng.integers(0,len(ctr),ns)]
        f.append([V[0],A[0],B[0],Ai[0],Bi[0],noise])
        diag.append(dict(tag=tag,sec=s,n=len(arr),vol=len(arr)*.074,real_amp=x.d.iloc[0],real_delta=x['diff'].iloc[0],
            scale0=np.sqrt(np.linalg.inv(P)[0,0]),scale1=np.sqrt(np.linalg.inv(P)[1,1]),
            anomaly_total=float((abs(ctr[:,0])>abs(V[0,0])).mean()),anomaly_ctr=float((abs(ctr[:,1])>abs(V[0,1])).mean())))
    V,A,B,Ai,Bi,N=[np.stack(q,axis=-2)for q in zip(*f)]
    h,a,ae=bf(V,A);k,b,be=bf(V,B);stat=h-k
    def simulate(q):
        n=N+amp*q
        r,d,de=bf(n,A);s,e,ee=bf(n,B)
        return r-s,d,e
    i,p,q=simulate(Ai if exact else A);j,r,t=simulate(Bi if exact else B)
    U=np.stack([A.ravel(),B.ravel()]).T
    inv=np.linalg.pinv(U)
    R=V.ravel()@inv.T
    boot=(N.reshape(len(N),-1)@inv.T)
    lower,upper=np.quantile(R-boot,[.025,.975],axis=0)
    prior=dict(tag=tag,used=' '.join(str(i)for i in secs),robust=robust,amp=amp,pureinj=exact,selection=selection)
    row=dict(prior,ns=ns,score=stat,A=a,Ae=ae,B=b,Be=be,Ad=R[0],Bd=R[1],Alo=lower[0],Ahi=upper[0],Blo=lower[1],Bhi=upper[1],
          Ascore50=np.median(i),Bscore50=np.median(j),Afalse=np.mean(i<=0.),Bfalse=np.mean(j>=0.),
          Age=np.mean(i>=stat),Bge=np.mean(j>=stat),correctA=np.mean(p-a),correctB=np.mean(t-b))
    return row,diag
def analyze(tags,run=False):
    rows=[];diags=[];stats=[]
    for tag in tags:
        if run:v=controls(tag)
        else:v=pd.read_parquet(DIR/f'control_{tag}.parquet')
        r,d=evalraw(tag,v)
        diags.extend(d)
        rows.append(r)
        print(tag,'score A B FA FB A_ge B_ge',np.round([r[k]for k in ['score','A','B','Afalse','Bfalse','Age','Bge']],5),flush=True)
        if tag in ('primary','outsidequad','mix','short','altern','unweighted'):
            for opts in [dict(secs=(s,))for s in SECS]+[dict(secs=tuple(i for i in SECS if i!=s))for s in SECS]+[
                 dict(secs=(1,105,106)),dict(secs=(28,95)),dict(amp=1250.),dict(amp=2050.),dict(robust=False),
                 dict(exact=True),dict(selection='match')]:
                rows.append(evalraw(tag,v,**opts)[0])
        arr=[image(s,**MODELS[tag])for s in SECS]
        stats.append(summary(arr,'ctrl'+tag))
    if len(tags)==len(MODELS):
        pd.DataFrame(rows).to_csv(DIR/'control_summary.csv',index=False)
        pd.DataFrame(diags).to_csv(DIR/'control_vol.csv',index=False)
        pd.DataFrame(stats).to_csv(DIR/'control_peaks.csv',index=False)
if __name__=='__main__':
    analyze([k for k in sys.argv[1:]if k in MODELS] or list(MODELS),run='reuse'not in sys.argv)
