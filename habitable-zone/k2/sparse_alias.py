"""Exploratory aliases for discovery clocks before any return-window request.

The same first and last peaks are conditioned upon for all cycle counts.
No data from the return windows are accessed. The exposure and noise scale
for the idealized power estimate represent the discovery instrument.
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import qmc,truncnorm
from scipy.special import log_ndtr,logsumexp
from sparse_event_search import load,inputs,save,OUT
from sparse_event_kernel import geometry,duration_reference
from joint import CAD,win,shape

WEAK=(211894013,211597295,212694315)
DUALS=(211949497,212456147,212552611)
RANGES={16:(3262.5,3342.),17:(3346.,3414.),18:(3418.54,3469.38)}


def cases():
    for q in pd.read_csv('findings/singlefold/sensitivity.csv').itertuples():
        if q.epic in WEAK:
            # The ratio is conditional on endpoints; add all observed cycles.
            yield q.epic,q.sign,q.first,q.first+2*q.p,q.d,2,'periodic'
    pairs=pd.read_csv(OUT/'double.csv.gz').sort_values('rank',ascending=False)
    for q in pd.concat([pairs[pairs.sign==1],pairs[pairs.sign==-1].drop_duplicates('epic').head(3)]).drop_duplicates(['epic','sign']).itertuples():
        yield q.epic,q.sign,q.a,q.b,q.d,q.cycles,'pair'


def modes(e,c):
    _,fc,ss,_=inputs(e,c)
    _,t,f,s,_,q=fc[0];_,u,y,w=ss[0]
    yield 'FCOR',t,f,s,1
    yield 'SFF',u,y,w,1
    flag=q==0
    yield 'clean2',t[flag],f[flag],s,2


def infer(star,e,sg,a,b,d,j,t,f,s,degree,m=13):
    # The nearest centers in discovery remain the same across the local prior.
    p=(b-a)/j
    ix=range(int(np.ceil((t.min()-a-.3*d)/p)),int(np.floor((t.max()-a+.3*d)/p))+1)
    terms=[]
    for n in ix:
        tc=a+n*p
        w=win(t,f*sg,s,tc,d,degree,4.0)
        if w is not None:terms.append((n,w))
    if not ({0,j}<={n for n,w in terms}):return None
    g=qmc.Sobol(4,scramble=True,seed=e).random_base2(m)
    lo=np.array([-.56,-.56,np.log(.57),.035]);hi=np.array([.56,.56,np.log(1.60),.35])
    l,r,w,h=(lo+g*(hi-lo)).T
    width=d*np.exp(w)
    period=p+d*(r-l)/j
    epoch=a+l*d
    scale=1/4500.**2
    den=np.full(len(l),scale);num=np.zeros(len(l))
    event_z=[];other_z=[]
    for n,v in terms:
        dt=((1.-n/j)*l+(n/j)*r)*d
        p0=shape(v.x,d)
        z=-float(p0@v.ky)/np.sqrt(p0@v.K@p0)
        (event_z if n in (0,j)else other_z).append(z)
        # Only rows with nonzero template weight are required.
        keep=abs(v.x)<1.98*d+.5*CAD
        profile=shape(v.x[None,keep]-dt[:,None],width[:,None],h[:,None])
        den+=np.einsum('ij,ij->i',profile,profile@v.K[keep][:,keep])
        num-=profile@v.ky[keep]
    sigma=den**-.5;z=num*sigma
    depth=np.maximum(0.,num/den)
    ratio,prior=geometry(period,width,star,depth)
    # log-uniform periods, uniform phase, geometric P^-2/3, and
    # the endpoint-to-period Jacobian 1/j. Comparable only within a pair.
    geom=np.log(np.maximum(prior,1e-300))
    plaus=geom-(8./3.)*np.log(period/(b-a))-np.log(j)
    ell=.5*z**2+log_ndtr(z)+np.log(2.*sigma/4500.)
    w=ell+plaus
    weight=np.exp(w-logsumexp(w))
    eff=1./np.sum(weight**2)
    count=1024
    rng=np.random.default_rng(e)
    ii=np.searchsorted(np.cumsum(weight),(np.arange(count)+rng.random())/count)
    dep=truncnorm.ppf(rng.random(count),-z[ii],np.inf,loc=num[ii]/den[ii],scale=sigma[ii])
    data=np.c_[epoch[ii],period[ii],width[ii],h[ii],dep]
    row=dict(nobs=len(terms),extra=len(other_z),first_z=event_z[0],last_z=event_z[1],
             extra_z=' '.join(str(round(v,3))for v in other_z),max_z=z.max(),
             ln_cond=logsumexp(w)-logsumexp(plaus),ln_relative=logsumexp(w)-np.log(len(w)),
             ess=eff)
    return row,data


def project(row,star,data,s):
    a,p,d,h,dep=data.T
    low,high=RANGES[star.test[0]]
    j=np.rint(((low+high)*.5-a)/p)
    times=a+j*p
    center=int(np.round(np.median(j)))
    n=np.maximum(0,np.floor((high-a)/p)-np.ceil((low-a)/p)+1)
    radius=star.r*109.076*np.sqrt(dep/1e6)
    shift=(a+center*p)
    sigma=24.*np.std(shift)
    sig=dep/s*np.sqrt(n*np.maximum(1.,(1.-1.3*h)*d/CAD-.28))
    # Upper bound at known timing and with white Gaussian noise.
    return dict(test=star.test[0],epoch=np.median(a),period=np.median(p),sd_period=np.std(p),
                depth=np.median(dep),duration=np.median(d),r50=np.median(radius),
                p_hz=np.mean((p>=star.prv)&(p<=star.pem)),
                center_cycle=center,approximate_midpoint=np.median(shift),sd_hours=sigma,
                coverage=np.mean(n>=1),coverage2=np.mean(n>=2),n_median=np.median(n),
                ideal_z=np.median(sig),p_z4=np.mean(np.exp(log_ndtr(sig-4.))))


def run(digest):
    stars=load(digest)
    rows=[]
    for e,sg,a,b,d,j0,kind in cases():
        r=stars[e]
        m=min(9,max(j0,int((b-a)/(.69*r.prv))))
        for label,t,f,s,degree in modes(e,r.train[0]):
            terms=[]
            for j in range(1,m+1):
                fit=infer(r,e,sg,a,b,d,j,t,f,s,degree)
                if fit is None:continue
                q,x=fit
                terms.append(dict(epic=e,sign=sg,kind=kind,source=label,primary=(j==j0),cycles=j,**q,**project(q,r,x,s)))
            if not terms:continue
            norm=logsumexp([u['ln_relative']for u in terms])
            for q in terms:
                q['conditional_share']=np.exp(q['ln_relative']-norm)
                rows.append(q)
        print(e,sg,'computed',flush=True)
    save('alias',rows)
    x=pd.DataFrame(rows)
    cols='epic source primary period first_z last_z extra_z ln_cond conditional_share p_hz ideal_z sd_hours coverage'.split()
    print(x[(x.sign==1)&((x.primary)|(x.conditional_share>.21))][cols].round(3).to_string(index=False))


if __name__=='__main__':run(sys.argv[1])
