"""Diagnostic of the original 3-visit prediction using only later S110 bytes.
Excluding the originally reported outliers. Importance over posterior transit
shapes and independent draws from the *prior* on the S110 correlated noise.
Cross-checks direct nested evidence differences, no new photometry involved.
"""
from toi2493_fit import *
from scipy.stats import qmc
from scipy.special import ndtr
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import json
PREDIR=out/'predict';PREDIR.mkdir(exist_ok=True)
@lru_cache(None)
def catalog(tag):
    v=[json.loads(p.read_text())for p in sorted(FITS.glob(tag+'_*.json'))]
    return logsumexp([r['logZ']+r['offset']for r in v])-np.log(len(v))
def hyper(u):
    # Inverse CDFs of exactly the same priors as Fit.pt for S110
    return np.exp(trunc(u[:,0],np.log(600.),1.6,-2.,10.4)),np.exp(np.log(.013)*(1.-u[:,1])+.5*u[:,1]),.16*prior(u[:,2])
@lru_cache(32)
def obj(tag):return Fit(tag,ns=5).extra
def lnw(j):
    w=softmax(j)
    return logsumexp(j),1./(w@w),w.max()
def known(w):
    y=w.o.y
    t=w.o.x+w.o.E0+w.o.P0*w.cy
    assert max(abs(t-w.o.s[0].t))<1.e-9
    fixed=1620.*trapezoid(t-PRED)
    return y+fixed
def quadrature(tag,n):
    # Legendre nodes on CDFs, including tails. Direct integration of the null
    # and the specified initial trapezoid after the 3 percent screen.
    w=obj(tag)
    x,a=leggauss(n)
    u=(x+1.)*.5
    d=np.array(np.meshgrid(u,u,u,indexing='ij')).reshape(3,-1).T
    wt=np.log(np.prod(np.array(np.meshgrid(a/2,a/2,a/2,indexing='ij')),axis=0).ravel())
    amp,rho,le=hyper(d)
    y,z=w.o.y,known(w)
    l=np.array([[w.ll(f,[s],r,b)for f in (y,z)]for s,r,b in zip(le,amp,rho)])
    n0,n1=logsumexp(l+wt[:,None],axis=0)
    direct=catalog(tag)-catalog('train')-n0
    return dict(case=tag,num=n,total_n=w.n,ld0=n0,ld1=n1,logfixed=n1-n0,logpred_direct=direct)
@lru_cache(None)
def trials():
    f,w,a=summary('train')
    i=np.random.default_rng(410580).permutation(len(f))
    v=np.cumsum(w[i]);v[-1]=1.
    return v,f.iloc[i][['T','period','k','b','aR','e','om','u','v']].to_numpy()
def sample(tag,seed,power):
    w=obj(tag)
    c,vec=trials()
    u=qmc.Sobol(4,seed=seed,scramble=True).random_base2(power)
    amp,rho,le=hyper(u)
    p=vec[np.searchsorted(c,u[:,3])]
    y=w.o.y
    r=np.empty((len(p),2))
    for i,(a,b,s)in enumerate(zip(amp,rho,le)):
        r[i,0]=w.ll(y,[s],a,b)
        r[i,1]=w.ll(w.curve(*p[i]),[s],a,b)
    z0,n0,p0=lnw(r[:,0]);z1,n1,p1=lnw(r[:,1])
    return dict(case=tag,seed=seed,n=len(p),l0=z0-np.log(len(p)),l1=z1-np.log(len(p)),delta=z1-z0,
        essnull=n0,esspred=n1,maxnull=p0,maxpred=p1)
def go(tag,seed=349324,power=16,reps=5):
    f=PREDIR/(tag+'_quads.csv');s=PREDIR/(tag+'_mc.csv')
    if not f.exists():
        g=[]
        for n in [18,28,38]:
            q=quadrature(tag,n)
            print(tag,n,'null',round(q['ld0'],4),'fixed',round(q['logfixed'],3),'joint-test',round(q['logpred_direct'],3),flush=True)
            g.append(q)
        pd.DataFrame(g).to_csv(f,index=False)
    if s.exists():return
    rows=[]
    for i in range(reps):
        row=sample(tag,seed+i,power)
        print(tag,i,'null',round(row['l0'],3),'pred',round(row['delta'],4),'ESS',int(row['essnull']),int(row['esspred']),flush=True)
        rows.append(row)
    pd.DataFrame(rows).to_csv(s,index=False)
def table_pred():
    rows=[]
    for file in sorted(PREDIR.glob('*_mc.csv')):
        a=pd.read_csv(file);tag=a['case'].iloc[0]
        b=pd.read_csv(PREDIR/(tag+'_quads.csv'))
        q=b.iloc[-1].to_dict()
        q.update(n_total=a.n.sum(),reps=len(a),null_diff=logsumexp(a.l0)-np.log(len(a))-q['ld0'],
              quad_change=b.ld0.iloc[-1]-b.ld0.iloc[-2],lnpred=logsumexp(a.l1)-logsumexp(a.l0),
              sd=a.delta.std(),miness=a.esspred.min())
        rows.append(q)
    v=pd.DataFrame(rows)
    v.to_csv(out/'predict_s110.csv',index=False)
    print(v.round(4).to_string(index=False))
if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag=='table':table_pred()
        else:go(tag)
