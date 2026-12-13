"""Aperture-level diagnostic on measurements excluded from the default fit.
All computations use ppm, BTJD, and unnormalized, positive decrement templates.
The predictive comparisons integrate the same red-noise nuisance grid with and
without a proposed signal. They cannot establish planetary identity.
"""
import numpy as np
from scipy.special import logsumexp,softmax,ndtr
from scipy.optimize import brentq
from celerite2 import terms,GaussianProcess,driver
from scipy.linalg import solve_triangular
def robust(x):
    return np.nanmedian(abs(x-np.nanmedian(x)))*1.482602
def basis(t,degree=1):
    z=t-np.median(t)
    return np.column_stack([z**d for d in range(degree+1)])
def projector(t,X,scale,amp,rho):
    """Log normalization with flat coefficients and inverse-Cholesky residuals."""
    gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
    gp.compute(t-t.min(),yerr=scale)
    inv=1./np.sqrt(gp._d)
    def white(Y):
        Y=np.array(Y,order='C',dtype='f8',copy=True)
        driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Y)
        return Y*inv[:,None]
    Q,R=np.linalg.qr(white(X),mode='reduced')
    const=-np.log(np.abs(np.diag(R))).sum()-.5*np.log(gp._d).sum()
    def apply(Y,coef=False):
        A=white(Y)
        e=Q.T@A
        if coef:return solve_triangular(R,e)
        return A-Q@e
    return const,apply
def grid(red='reference'):
    # Equal grid weights in log amplitude and log correlation length. A 10 ppm
    # low end includes nearly white alternatives at this precision. Hours to days.
    if red=='small':
        return [(r,x/24.)for r in [15.,35.,80.,170.]for x in [.5,1.5,4.]]
    if red=='white':return [(1.e-4,1./24.)]
    if red=='broad':return [(r,x/24.)for r in [100.,200.,400.,800.,1600.,3200.,6400.]for x in [.5,1.5,4.5,13.5]]
    return [(r,x/24.) for r in [10.,25.,60.,150.,375.,930.,2330.,5800.] for x in [.5,1.5,4.5,13.5]]
def qnorm(m,s,l):
    weights=softmax(l)
    def cdf(x):return ndtr((x-m)/s)@weights
    return [brentq(lambda x:cdf(x)-p,np.min(m-12*s),np.max(m+12*s))for p in (.16,.5,.84)]
def fixed(t,y,X,s,g,ref=811.,red='reference',out=False):
    assert len(s)==len(t) and np.all(np.diff(t)>0)
    Y=np.column_stack([y,g])
    L=[]
    for amp,rho in grid(red):
        const,f=projector(t,X,s,amp,rho)
        r,h=f(Y).T
        den=h@h
        sd=1./np.sqrt(den);m=-(r@h)/den
        ll=const-.5*(r@r)
        peak=ll+.5*(m/sd)**2
        ls=peak-.5*((ref-m)/sd)**2
        L.append([amp,rho,ll,m,sd,peak,np.log(sd)+peak,ls])
    r,b,ll,mu,se,lmax,lt,ls=np.array(L).T
    # Descriptive free-amplitude estimates. Common improper priors cancel
    # only in the two fixed-hypothesis comparisons below.
    lo,mid,hi=qnorm(mu,se,lt)
    results=dict(delta=logsumexp(ls)-logsumexp(ll),depth=mid,
                 lo=mid-lo,hi=hi-mid,sc=mid/(.5*(hi-lo)),
                 red_rms=np.exp(softmax(lt)@np.log(r)),white=np.median(s))
    if not out:return results
    yfit=np.column_stack([y+g*mid])
    coeff=sum(w*projector(t,X,s,amp,rho)[1](yfit,True)[:,0]
              for w,(amp,rho) in zip(softmax(lt),grid(red)))
    return results,y-X@coeff

