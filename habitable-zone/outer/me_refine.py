"""Conditional ephemerides from MEarth only. Alias uncertainty is represented
by distinct tests. This is a local sensitivity distribution, not the global
probability of any planet. Every input and output precedes TESS measurements.
"""
from me_inventory import *
from scipy.special import log_ndtr
from scipy.stats import qmc
from functools import lru_cache
BYEAR=(2458250.,2461650.)
@lru_cache(None)
def grid(m):
    return np.vstack((np.zeros((1,3)),2.*qmc.Sobol(d=3,scramble=True,seed=11349).random_base2(m)-1.))
def pooled(series,tc,p,h,s):
    # Marginal likelihood of one common signed depth over a fixed set of
    # nights. A half-normal 10,000 ppm prior integrates through zero.
    weight=np.zeros(len(tc));prod=np.zeros(len(tc))
    for k,n in series.items():
        num=int(np.rint((np.mean(n.t)-tc[0])/p[0]))
        delta=n.t[None,:]-(tc+num*p)[:,None]
        duration=h[:,None]/24.
        def f(shift):return np.clip(.5+(.5*duration-np.abs(delta+shift))/(.18*duration),0.,1.)
        shape=(f(-n.expo*.5)+4.*f(0.)+f(n.expo*.5))/6.
        wr=shape*n.w
        X=wr@n.X
        # Use all usable points, including a wing at the boundary. No cut
        # changes observation membership from one local grid point to another.
        weight+=np.maximum(0.,np.sum(shape*wr,axis=1)-np.sum((X@n.C)*X,axis=1))
        prod+=s*(shape@n.q)
    w=weight+1.e-8
    z=prod/np.sqrt(w)
    return .5*z*z-.5*np.log(w/1.e-8)+log_ndtr(z)+math.log(2.)
def fit(tm,models,r,m=12):
    t,p,h,sign=[float(r[k])for k in ('epoch','period','hour','sign')]
    obs=batch(models[0],r)
    ii=[v['cycle']for v in obs if v['z']>=1.5 and v['bins']>=2]
    assert len(ii)>=2
    span=int(max(ii)-min(ii));ref=int(round((max(ii)+min(ii))/2.))
    assert span>=1
    gridbase=grid(m)
    u,v,w=gridbase.T
    # Deliberately local period/phase perturbations. Equal priors on aliases
    # are not assumed. Every retained alias enters the family correction.
    t0=t+ref*p
    tc=t0+.50*h*u/24.;period=p+.90*h*v/24./span;duration=h*np.exp(math.log(1.25)*w)
    vals=[]
    for data in models:
        use={}
        for k in list(data):
            i=int(round((k+.8-t0)/p));center=t0+i*p
            if abs(center-(k+.8))>1.6+abs(i/span)*h/24.:continue
            if isinstance(data[k],np.ndarray):data[k]=night(data[k])
            a=data[k];pad=h/24.*(1.4+.91*abs(i)/span)
            if np.min(abs(a.t-center))<pad:use[k]=a
        vals.append(np.concatenate([pooled(use,tc[j:j+512],period[j:j+512],duration[j:j+512],sign)for j in range(0,len(tc),512)]))
    # Averaging log likelihoods avoids counting the common data twice.
    # Temper it further for non-white residuals. This approximates uncertainty
    # for forecasting and is not a detection significance.
    logw=(vals[0]+vals[1])*.30-.5*((u/.65)**2+(v/.65)**2+(w/.93)**2)
    wgt=np.exp(logw-logw.max());wgt/=wgt.sum()
    if 1./(wgt@wgt)<25. and m<15:return fit(tm,models,r,m+1)
    tmean=t0+wgt@(tc-t0);pmean=p+wgt@(period-p);hmean=wgt@duration
    X=np.column_stack([tc-tmean,period-pmean])
    cov=(X.T*wgt)@X
    cov[0,0]+=(.11*h/24.)**2
    cov[1,1]+=(.20*h/(24.*span))**2
    depth=.5*(float(r['clear_d'])+float(r['all_d']))
    return dict(which=r['which'],tic=r['tic'],obj=r['name']or'2MASS J'+tm,role='prospective',sign=int(sign),epoch_bjd=tmean,period=pmean,hour=hmean,v00=cov[0,0],v01=cov[0,1],v11=cov[1,1],jitter_min=4.,depth_ppm=depth,r_proxy=float(r['r_proxy']),reference_cycle=ref,discovery_span_cycles=span,grid_size=len(tc),ess=1./(wgt@wgt))
def controls():
    out=[]
    for row in getcsv('planets.csv'):
        if row['tic']not in {'92226327','410153553','67646988'}:continue
        name=row['pl_name']
        if row['tic']=='67646988':
            rr=next(q for q in getcsv('known_mask.csv')if q['tic']==row['tic'])
            t,p,h=[float(rr[k])for k in ['epoch','period','duration']];d=102477.
        else:
            t,p,h=[float(row[k])for k in ['pl_tranmid','pl_orbper','pl_trandur']]
            # 0.3891% is the published transit depth in Exo.MAST. The older
            # host summary contains 696, which is not used for this control.
            d=3891. if row['tic']=='410153553' else float(row['depth'])
        out.append(dict(which='CAL'+str(len(out)+1),tic=row['tic'],obj=name,role='retrospective',sign=1,epoch_bjd=t,period=p,hour=h,v00=0.,v01=0.,v11=0.,jitter_min=3.,depth_ppm=d,r_proxy=float(row['pl_rade']),reference_cycle=0,discovery_span_cycles=0,grid_size=0,ess=0.))
    assert len(out)==4
    return out
def series(r):
    t,p,h,c0,c1,c2,j=[float(r[k])for k in ['epoch_bjd','period','hour','v00','v01','v11','jitter_min']]
    n=np.arange(int(np.ceil((BYEAR[0]-t)/p)),int(np.floor((BYEAR[1]-t)/p))+1)
    b=t+n*p
    sig=np.sqrt(c0+2.*n*c1+n*n*c2+(j/1440.)**2)
    return n,b,sig
def generate():
    rows=getcsv('derived/hypotheses.csv.gz');out=[];ep=[]
    grouped=defaultdict(list)
    for r in rows:grouped[r['tm']].append(r)
    for i,(tm,group)in enumerate(grouped.items()):
        z=stack(tm);models=[component(z,j)for j in (False,True)]
        for r in group:out.append(fit(tm,models,r))
        print(i+1,len(grouped),tm,len(out),flush=True)
    out+=controls()
    for r in out:
        n,b,sig=series(r)
        for k,t,e in zip(n,b,sig):
            ep.append(dict(which=r['which'],cycle=k,BJD_TDB=t,sigma_day=e,usable=int(e*24.<=.7*r['hour'])))
    write('derived/forecast.csv',out);write('derived/epochs.csv.gz',ep)
    print('forecasts',len(out),'epochs',len(ep),flush=True)
if __name__=='__main__':generate()
