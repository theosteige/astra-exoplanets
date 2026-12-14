"""Fixed campaign 17 prediction scans. No file, network or target operations."""
from types import SimpleNamespace as NS
import math
import numpy as np
from scipy.special import logsumexp,log_ndtr,ndtr,ndtri
from scipy.ndimage import median_filter
from interval17_plan import CAD,ALPHA,FAMILY,STRESS,ALL,expected
from interval17_data import nearest,MASK
def shape(x,d):
    # Exact boxcar integral of a trapezoid with symmetric 13.5% ingress.
    def area(x):
        u=np.clip(x/d+.5,0.,1.)
        return (np.minimum(u,.135)**2-np.maximum(u-.865,0.)**2)/.27+np.maximum(u-.135,0.)
    return d/CAD*(area(x+.5*CAD)-area(x-.5*CAD))
def mad(x):
    return 1.4826022185*np.median(np.abs(x-np.median(x)))
def noise(t,v):
    # Local trend here estimates dispersion only. Fit unfiltered values later.
    a=v-median_filter(v,33,mode='nearest');a-=np.median(a)
    k=np.diff(t)<1.4*CAD
    s=max(10.,mad(a),mad(np.diff(v)[k])/np.sqrt(2.))
    u=np.clip(a/s,-3.,3.)
    rho=float(np.clip(np.dot(u[1:][k],u[:-1][k])/max(1.e-8,np.sum(u[:-1][k]**2)),0.,.60))
    return float(s),rho
def prep(a,f=None,s=None):
    if not a.meta['usable']:return None
    u=NS(**vars(a))
    if f is not None:u.f=f
    if s is not None:u.s=s
    u.sf,u.rf=noise(u.t,u.f);u.ss,u.rs=noise(u.t,u.s)
    return u
def scatter(c,a):
    return (c/np.sqrt(np.maximum(a,1.e-30)))*(a>1.e-16)
def amplitude(c,a):return np.divide(c,a,out=np.zeros_like(c,dtype=float),where=a>1.e-16)
def window(s,c,d,strict=False):
    c=np.ravel(c);w=max(.31,4.*d)
    m=int(np.ceil(w/CAD))+3
    # Keep the true first and last sample once. Never extend past the visit.
    t=s.t;id=np.searchsorted(t,c)[:,None]+np.arange(-m,m)[None,:]
    idx=np.clip(id,0,len(t)-1);x=t[idx]-c[:,None]
    mask=(idx==id)&(abs(x)<=w)
    if strict:mask&=(s.flags[idx]&MASK)==0
    h=shape(x,d)*mask
    cover=np.sum(h,axis=1)*CAD/(.865*d)
    contacts=(h>.025).sum(axis=1)
    nminus=(mask&(x<-.66*d-.5*CAD)).sum(axis=1)
    nplus=(mask&(x>.66*d+.5*CAD)).sum(axis=1)
    opt=np.abs(nearest(c,s.marks)[1]);reset=np.abs(nearest(c,s.reset)[1])
    observed=(c>=t[0]-.5*CAD)&(c<=t[-1]+.5*CAD)
    good=observed&(cover>=.63)&(contacts>=2)&(nminus>=4)&(nplus>=4)&(mask.sum(axis=1)>=16)&(opt>.5*(CAD+d))
    return NS(c=c,d=d,x=x,idx=idx,m=mask,h=h,ok=good,obs=observed,cover=cover,contacts=contacts,opt=opt,reset=reset,
              clear=(reset>.5*(CAD+d)))
def project(w,v,sigma,rho,p=2,cut=False,pulses=False):
    # FWL in AR(1) whitened coordinates, with gap-aware transitions.
    ii=np.flatnonzero(w.ok);B=len(ii)
    n=14 if pulses else 1
    A=np.zeros((len(w.c),n));b=A.copy()
    if not B:return A,b
    x=w.x[ii];m=w.m[ii].copy();h=w.h[ii].copy()
    if cut:
        m[np.arange(B),np.argmax(h,axis=1)]=False
    y=-v[w.idx[ii]];d=w.d
    nuisance=[np.ones_like(x),x/.20]
    if p==2:nuisance.append((x/.20)**2)
    data=[h]
    if pulses:
        data.append((np.abs(x)<.5*CAD)*(.865*d/CAD))
        for sg in (1.,-1.):
            for tau in (.28*d,.65*d):
                for delay in (-.5*d,-.22*d,0.):
                    u=x*sg-delay
                    data.append(.865*d/CAD*(np.exp(-np.maximum(0.,u-.5*CAD)/tau)-np.exp(-np.maximum(0.,u+.5*CAD)/tau)))
    M=np.stack(nuisance+data+[y],axis=2)
    ar=np.where(m,np.arange(m.shape[1]),-1)
    prev=np.maximum.accumulate(ar,axis=1)
    prev=np.column_stack((np.full(B,-1),prev[:,:-1]));j=np.maximum(0,prev)
    r=np.where(m&(prev>=0),np.power(rho,np.maximum(.98,(x-x[np.arange(B)[:,None],j])/CAD)),0.)
    Z=(M-r[:,:,None]*M[np.arange(B)[:,None],j])*(m/np.sqrt(1.-r*r))[:,:,None]
    X=Z[:,:,:p+1];H=Z[:,:,p+1:-1];Y=Z[:,:,-1]
    sa=np.swapaxes(X,1,2)
    U=H-X@np.linalg.solve(sa@X,sa@H)
    A[ii]=np.sum(U*U,axis=1)/sigma**2
    b[ii]=np.einsum('ijk,ij->ik',U,Y)/sigma**2
    return A,b
def grid(s,q,offset=0.,centers=None):
    if centers is None:centers=expected(q,base=offset)
    w=window(s,centers,q.duration)
    a,b=project(w,s.f,s.sf,s.rf);a=a.reshape(centers.shape);b=b.reshape(centers.shape)
    good=w.ok.reshape(centers.shape);n=np.sum(good,axis=1)
    A=a.sum(axis=1);B=b.sum(axis=1)
    z=scatter(B,A);mu=q.depth*np.sqrt(A)
    cov=(n>=2)&(A>1.e-16);covered=float(q.weight[cov].sum())
    # Under a simple Gaussian working model for the discovery depth, `Z` is
    # sufficient. Unavailable bins and omitted tail mass receive unit likelihood.
    var=q.err**2+(.20*q.depth)**2
    def score(sign):
        lnr=-.5*np.log1p(A*var)+.5*((z*z)-(sign*z-mu)**2/(1.+A*var))
        # Positive-half support. A negative-amplitude fit cannot carry prior
        # mass in a sign-specific predictive comparison.
        lnr+=log_ndtr((q.depth+sign*B*var)/np.sqrt(var*(1.+A*var)))-log_ndtr(q.depth/np.sqrt(var))
        lnr=np.where(cov,lnr,0.)
        marginal=float(logsumexp(np.r_[np.log(q.weight)+lnr,np.log(max(1.e-30,1.-q.weight.sum()))]))
        lp=log_ndtr(-sign*z)-np.log(q.weight);lp=np.where(cov,lp,np.inf)
        i=int(np.argmin(lp))if cov.any()else int(np.argmin(abs(q.k)))
        return NS(sign=sign,i=i,marginal=marginal,lp=lp,lnr=lnr)
    prob=float(np.sum(q.weight*cov*ndtr(mu+ndtri(ALPHA*q.weight/FAMILY))))
    return NS(w=w,a=a,b=b,A=A,B=B,center=centers,good=good,n=n,z=z,mu=mu,covered=covered,
         predicted=prob,cov=cov,dip=score(1),rise=score(-1))
def score_row(g,q,u):
    i=u.i;sg=u.sign
    lp=float(u.lp[i]);p=min(1.,math.exp(min(lp,0.)))
    return dict(sign=sg,index=int(q.k[i]),shift=float(q.dt[i]),weight=float(q.weight[i]),n=int(g.n[i]),
        z=float(sg*g.z[i]),expected_z=float(g.mu[i]),depth=float(sg*amplitude(g.B[i],g.A[i])),
        err=float(1./np.sqrt(g.A[i]))if g.A[i]>0 else None,coverage=g.covered,power=g.predicted,
        weighted_score=-lp if math.isfinite(lp)else None,p_one=p,p_family=min(1.,FAMILY*p),p_30=min(1.,STRESS*p),p_all=min(1.,ALL*p),
        marginal=u.marginal,point_ln=float(u.lnr[i]),adequate=bool(g.cov[i]))
def local(s,q,c,sign):
    w=window(s,c,q.duration)
    A,B=project(w,s.f,s.sf,s.rf,pulses=True);B*=sign
    def score(w,v,sd,rho,p=2,cut=False):
        a,b=project(w,v,sd,rho,p,cut)
        return float(sign*scatter(b.sum(),a.sum()))
    lin=score(w,s.f,s.sf,s.rf,p=1)
    wing=score(w,s.f,s.sf,s.rf,cut=True)
    sff=score(w,s.s,s.ss,s.rs)
    wt=window(s,c,q.duration,True)
    strict=score(wt,s.f,s.sf,s.rf)
    sa=A.sum(axis=0);sb=B.sum(axis=0)
    # Half-normal marginal odds of common event trains with equal nominal area.
    v=max(q.depth,500.)**2;raw=sb/np.sqrt(sa+1./v)
    bf=np.log(2.)-.5*np.log1p(sa*v)+.5*raw**2+log_ndtr(raw)
    a=A[:,0];b=B[:,0];z=scatter(b,a)
    remove=scatter(a.sum()*0.+b.sum()-b,np.maximum(a.sum()-a,0.))
    clean=w.ok&w.clear
    parity=[]
    for j in [0,1]:
        t=np.arange(len(c))%2==j;parity.append((a[t].sum(),b[t].sum()))
    (a0,b0),(a1,b1)=parity
    odd=float((b0/a0-b1/a1)/np.sqrt(1./a0+1./a1))if min(a0,a1)>1.e-16 else None
    events=[dict(center=float(tc),observed=bool(w.obs[j]),used=bool(w.ok[j]),strict=bool(wt.ok[j]),
        contacts=int(w.contacts[j]),cover=float(w.cover[j]),gap_band=float(w.opt[j]),gap_reset=float(w.reset[j]),
        clear=bool(clean[j]),z=float(z[j]),depth=float(amplitude(b[j],a[j])),information=float(a[j]),removed_z=float(remove[j])) for j,tc in enumerate(c)]
    return dict(linear=lin,sff=sff,wing=wing,n_strict=int(wt.ok.sum()),strict=strict,impulse=float(bf[0]-bf[1]),
           pulse=float(bf[0]-logsumexp(bf[2:])+math.log(len(bf)-2)),best=float(bf[0]-max(bf[1:])),nstrong=int(sum(z>=1.)),
           nreset_free=int(clean.sum()),reset_free=float(scatter(b[clean].sum(),a[clean].sum())),drop=float(min(remove,default=0.)),
           odd=odd,share=float(max(a,default=0.)/max(1.e-16,sum(a))),zcheck=float(scatter(b.sum(),a.sum()))),events
def diagnostic(s,g,q,u,known=False):
    row=score_row(g,q,u)
    h,v=local(s,q,g.center[u.i],u.sign)
    assert abs(row['z']-h['zcheck'])<1.e-5
    del h['zcheck'];row.update(h)
    r=row;err=r['err'];depth=r['depth']
    within=bool(known or (err and abs(depth-q.depth)<=3.5*math.hypot(q.err,err,.20*q.depth) and .25*q.depth<=depth<=2.25*q.depth))
    r['consistent_depth']=within
    r['shape']=bool(r['nstrong']>=2 and r['drop']>=1.5 and r['wing']>=1.5 and r['share']<=.80 and
         r['impulse']>=0. and r['pulse']>=0. and (r['odd']is None or abs(r['odd'])<=3.5))
    r['robust']=bool(r['sff']>=1.5 and r['linear']>=2.5 and (r['n_strict']<2 or r['strict']>=1.5) and
              r['nreset_free']>=1 and r['reset_free']>=1.)
    r['local_pass']=bool(r['adequate'] and r['p_family']<=ALPHA and (known or r['marginal']>=math.log(3.)) and
                  r['shape'] and r['robust'] and within)
    other=g.rise if u.sign==1 else g.dip
    r['dominant']=bool(u.lp[u.i]<other.lp[other.i])
    r['supported']=bool(r['dominant'] and r['local_pass'])
    return r,v
def evaluate(s,q,offset=0.,centers=None,known=False):
    g=grid(s,q,offset,centers)
    return [(diagnostic(s,g,q,u,known),g)for u in (g.dip,g.rise)]
def shifted(q,frac):
    return q.period*frac/12.
