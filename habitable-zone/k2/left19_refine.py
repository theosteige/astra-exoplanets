"""Bounded refinement of strong coarse period seeds, symmetric under flux inversion."""
import numpy as np
from scipy.optimize import minimize
from joint import CAD,shape
from serendip_search import contrast
from triplet_fast import score
from left19_data import signal

def refine(t,y,e,p,d,sg):
    k=np.rint((t-e)/p).astype(int)
    x=t-e-k*p
    sub=abs(x)<min(.44*p,max(4.*d,.21))
    if sum(sub)<12:return
    i,j=np.unique(k[sub],return_inverse=True)
    if len(i)<2:return
    x=x[sub];v=-sg*y[sub];u=(k[sub]-i[0])/(i[-1]-i[0])
    n=np.bincount(j)
    h=x-(np.bincount(j,x)/n)[j]
    hh=np.maximum(np.bincount(j,h*h),1.e-14)
    def project(w):
        return w-(np.bincount(j,w)/n)[j]-h*(np.bincount(j,w*h)/hh)[j]
    z=project(v)
    def neg_snr(a):
        shift=d*(a[0]*(1.-u)+a[1]*u)
        a=project(shape(x-shift,a[2]*d))
        return -(a@z)/np.sqrt(max(1.e-12,a@a))
    options=dict(maxiter=45,maxls=25,ftol=1.e-10,eps=1.e-6)
    start=np.array([0.,0.,1.])
    b=[(-.45,.45),(-.45,.45),(max(.46,.60*CAD/d),1.55)]
    if b[-1][0]>=1.:return
    fit=minimize(neg_snr,start,bounds=b,method='L-BFGS-B',options=options)
    first,last,width=fit.x
    if not np.isfinite(fit.fun):return
    dp=d*(last-first)/(i[-1]-i[0])
    return e+first*d-i[0]*dp,p+dp,width*d,bool(fit.success),int(fit.nfev),float(neg_snr(start)-fit.fun)

def secondary(data,a,r):
    _,fc,ch=signal(a)
    for sg in (-1,1):
        choices=[v for v in data['tested'] if v['sign']==sg and v['track']in ('dense','pair','compact')
             and v['min_n']>=2 and v['min_z']>=5.2 and v['min_drop']>=1.25 and v['offset_z']>=3.2
             and .10<=v['radius']<=3.5 and .20<=v['duration_ratio']<=1.80]
        for row in sorted(choices,key=lambda x:-x['score'])[:6]:
            init=dict(init_epoch=row['epoch'],init_period=row['period'],init_duration=row['duration'],
                      init_score=row['score'],init_pass=row['screen'])
            ephemeris=refine(*a.fc,row['epoch'],row['period'],row['duration'],sg)
            if ephemeris is None:continue
            e,p,d,converged,nfev,gain=ephemeris
            if row['track']=='compact':
                q,detail=score(fc,ch,r,sg,e,d,p)
            else:
                q,detail=contrast(fc,ch,r,sg,e,d,p)
                ratio=q['duration_ratio']=d*24./(r.dur_h*(p/r.prg)**(1./3.))
                q['screen']=bool(q['min_z']>=4.4 and q['offset_z']>=3.40 and q['min_drop']>=1.75 and
                      q['max_odd']<3.35 and q['offset_drop']>1.25 and q['max_chi']<7. and
                      q['max_jump_share']<.80 and q['min_n']>=2 and .32<ratio<1.45 and
                      .94*r.prv<p<1.04*r.pem and .15<q['radius']<=2.80)
            if row['track']!='compact':
                q.update(geometric(r,detail,d,p))
                q['diagnostic']=bool(q['diagnostic']and converged and gain>=-1.e-7)
            q['screen']=bool(q['screen']and converged and gain>=-1.e-7)
            seed=dict(epic=r.epic,campaign=a.c,tier=r.tier,track='refine_'+row['track'],sign=sg,
                      epoch=e,duration=d,period=p)
            data['tested'].append(dict(**seed,**init,converged=converged,nfev=nfev,gain=gain,**q))
            data['events'].extend(dict(**seed,**entry)for entry in detail)

def geometric(r,detail,d,p):
    """Sensitivity-only diagnostic. Decisions use the original full event set."""
    from serendip_search import stats
    bad={q['cycle'] for q in detail if q['source']=='offset' and q['sample_share']>=.80}
    if not bad:return dict(omitted=0,diagnostic=False)
    use=[q for q in detail if q['cycle']not in bad]
    values=[stats([v for v in use if v['source']==s]) for s in ('FCOR','SFF','PDC','offset')]
    a,b,c,off=values
    dep=np.median([v['depth']for v in (a,b,c)])
    rad=r.r*109.076*np.sqrt(max(0.,dep)*1.e-6*(1.+getattr(r,'blend',0.)))
    n=min(v['n']for v in values)
    z=min(v['z']for v in (a,b,c))
    drop=min(v['drop']for v in (a,b,c))
    chi=max(v['chi']for v in (a,b,c))
    odd=max([abs(v['odd'])for v in (a,b,c)if np.isfinite(v['odd'])]+[0.])
    ok=bool(n>=4 and z>=4.4 and off['z']>=3.4 and drop>=1.75 and odd<3.35 and off['drop']>1.25
          and chi<7 and .32<d*24./(r.dur_h*(p/r.prg)**(1./3.))<1.45 and .94*r.prv<p<1.04*r.pem and .15<rad<=2.8)
    return dict(omitted=len(bad),omitted_cycles=' '.join(map(str,sorted(bad))),remaining=n,diagnostic=ok,
         trimmed_z=z,trimmed_drop=drop,trimmed_offset=off['z'],trimmed_offset_drop=off['drop'],
         trimmed_radius=rad,trimmed_chi=chi,trimmed_odd=odd)
