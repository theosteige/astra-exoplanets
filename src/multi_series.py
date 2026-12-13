"""Visit definition for the bright-star signals.

Fixed survey windows, known transit masks, local photometry in units of the target.
No external velocities or ground photometry used to select or refine the clocks.
"""
from prepare import *
from sparse_follow import qlp
from hip_auxlikelihood import fixed,grid,projector,basis,robust
from hip_phot import transit,scaleas,duration
from types import SimpleNamespace
from scipy.special import logsumexp,softmax
from scipy.optimize import least_squares,minimize
from short_check import trapezoid
import warnings
U=R/'bright';U.mkdir(exist_ok=True)
A=80682484;B=28116365;G=63698669;J=356158613;H=304142124
KEYS={A:'p1',B:'p50',G:'p51',J:'p1',H:'p10'}
OTHERS={A:[10],H:[36]}
@lru_cache(None)
def star(t):
    k=str(t)+'_'+KEYS[t]
    m=json.loads((R/'visits'/(k+'.json')).read_bytes())
    z=pd.read_csv(R/'short_check/C.csv').query('typ=="pdc" and tic==@t').iloc[0]
    spec=json.loads(Path(f'ref/tic{t}.json').read_bytes())['stellar_parameters'][1]
    mass,emass,rad,erad=[float(spec[v])for v in ['mass','mass_e','srad','srad_e']]
    u,v={A:(.317,.266),B:(.41,.239),G:(.36,.25),J:(.49,.2),H:(.39,.24)}[t]
    return SimpleNamespace(t=t,p=m['period'],e=m['epoch'],d=m['hours']/24.,rate=z.raw_dep,mag=m['tmag'],M=mass,R=rad,em=emass,er=erad,
            k=k,full=OTHERS.get(t,[]),secs=[s for s,h in m['sources']],u=u,v=v,teff=float(spec['teff']or 3980.))
@lru_cache(70)
def lc(t,s,mode='pdc'):
    if s in OTHERS.get(t,[]):
        a=qlp(t,s)
        field='SAP_FLUX'if mode=='sap'else('DET_FLUX'if 'DET_FLUX'in a else'KSPSAP_FLUX')
        fac=1.
        dt=np.nanmedian(np.diff(a['TIME']))
    else:
        with np.load(cache(t,s))as h:a=dict(h)
        meta=json.loads(cache(t,s).with_suffix('.json').read_bytes())
        field='SAP_FLUX'if mode=='sap'else'PDCSAP_FLUX'
        fac=meta['CROWDSAP']if mode=='sap'else 1.
        dt=meta['TIMEDEL']
    x=a['TIME'].astype(float);y=a[field].astype(float)
    e=a.get(field+'_ERR',np.ones_like(x)).astype(float)
    q=a['QUALITY'];ok=np.isfinite(x+e+y)&(e>0)&(y>0)
    return SimpleNamespace(t=x,y=y,e=e,qual=q,ok=ok&(q==0),valid=ok,dt=dt,fac=fac,s=s,a=a,mode=mode,lo=np.nanmin(x),hi=np.nanmax(x))
def block(t,x,fac=1.65):
    mask=np.zeros_like(x,dtype=bool)
    if fac<=0:return mask
    for r in signals(t).itertuples():
        if .3<r.pl_orbper<5000.:
            d=r.pl_trandur/24.
            if not .008<d<.55:d=.121
            mask|=abs(delta(x,r.pl_orbper,r.t0))<d*.5*fac
    return mask
def cycles(v,p,e,d):
    return np.arange(int(np.ceil((v.lo-e-.5*d)/p)),int(np.floor((v.hi-e+.5*d)/p))+1,dtype=int)
def vis(v,t,tc,d,cy,degree=1,width=3.,fac=1.65,policy='clean',binwin=1,maxspan=.99):
    span=min(maxspan,max(.25,d*width))
    x=v.t-tc
    ok=v.ok.copy()
    if policy=='extend':ok=v.valid&((v.qual&~(128|4096|32768|16384))==0)
    ok&=~block(t,v.t,fac)
    i=np.flatnonzero((abs(x)<span)&ok)
    if len(i)<11 or sum(abs(x[i])<.525*d)<max(1.9,.2*d/v.dt):return
    # Do not tie a trend across a long gap.
    i=min(np.split(i,np.flatnonzero(np.diff(v.t[i])>max(.16,d*.95))+1),key=lambda ii:np.min(abs(x[ii])))
    if len(i)<11:return
    xx=x[i];off=abs(xx)>.75*d
    if off.sum()<6 or sum(abs(xx)<.525*d)<max(1.9,.2*d/v.dt):return
    y=v.y[i];err=v.e[i]
    f0=np.median(y[off])
    y=(y/f0-1.)*1.e6/v.fac;err=(err/f0)*1.e6/v.fac
    groups=(np.diff(xx)<1.5*v.dt)&off[:-1]&off[1:]
    wn=robust(np.diff(y)[groups])/np.sqrt(2.)if groups.sum()>4 else robust(np.diff(y))/np.sqrt(2.)
    if not wn>0.:return
    ffac=wn/np.median(err)
    # Impute uncertainty for products lacking per-point errors.
    err*=ffac if not .02<ffac<50. else max(.8,ffac)
    # Exclude isolated spikes >8 local differences, never individual low cadences.
    bad=np.zeros(len(i),bool)
    bad[1:-1]=(y[1:-1]-np.maximum(y[:-2],y[2:]))>8*wn
    i=i[~bad];xx=xx[~bad];y=y[~bad];err=err[~bad]
    n0=len(i);exp=v.dt
    if binwin>1 and exp<.002:
        gb=np.floor((v.t[i]-v.t[i[0]])/v.dt/binwin+.0001).astype('i8')
        wt=err**-2.
        den=np.bincount(gb,weights=wt);q=np.bincount(gb)>=max(1,.70*binwin)
        avg=lambda v:np.bincount(gb,weights=v*wt)[q]/den[q]
        xx=avg(xx);y=avg(y);err=1./np.sqrt(den[q]);exp*=binwin
    if len(xx)<7 or not np.all(np.diff(xx)>0):return
    X=basis(xx,degree)
    return SimpleNamespace(tic=t,s=v.s,t=xx+tc,x=xx,y=y,err=err,dt=exp,d=d,degree=degree,X=X,n=len(xx),tc=tc,
              cy=int(cy),wn=wn,n0=n0,inside=sum(abs(xx)<.5*d),left=sum(xx<-.75*d),right=sum(xx>.75*d),width=width,fac=fac,
              flagcount=sum(v.qual[i]!=0),dt0=v.dt,mode=v.mode,ids=i,base=f0)
def windows(t,p=None,e=None,d=None,mode='pdc',others=True,**kwargs):
    h=star(t);p=p or h.p;e=e or h.e;d=d or h.d
    for s in sorted(h.secs+(h.full if others else [])):
        v=lc(t,s,mode)
        for i in cycles(v,p,e,d):
            w=vis(v,t,e+i*p,d,i,**kwargs)
            if w is not None:yield w
def signal(w,sh=0.,d=None):
    return trapezoid((w.x[:,None]-sh+np.linspace(-.48,.48,17)*w.dt)/(d or w.d)).mean(1)
def evaluate(w,dep,red='reference',model=None):
    g=signal(w)if model is None else model
    z=fixed(w.x,w.y,w.X,w.err,g,dep,red=red)
    return dict(tic=w.tic,s=w.s,cy=w.cy,t=w.tc,N=w.n,nin=w.inside,left=w.left,right=w.right,wn=w.wn,exp=w.dt,flag=w.flagcount,**z)
def alias(t,div=18):
    h=star(t)
    z=list(windows(t))
    orig=pd.DataFrame([evaluate(w,h.rate)for w in z])
    orig.to_csv(U/f'sample_{t}.csv',index=False)
    mult=int(np.gcd.reduce(orig.cy.to_numpy()))
    print(t,'seen',len(z),'GCD',mult,'total',round(orig.delta.sum(),2))
    rows=[];tab=[]
    for j in range(1,div+1):
        p=h.p*mult/j
        if p<max(.35,4.*h.d):break
        obs=np.array([w.tc for w in z])
        more=[]
        for w in windows(t,p=p):
            if np.min(abs(obs-w.tc))<.5*h.d:continue
            a=evaluate(w,h.rate)
            q=fixed(w.x,w.y,w.X,w.err,signal(w),.65*h.rate)
            a.update(alias=j,P=p,low=q['delta'])
            more.append(a);tab.append(a)
        lost=[o for o in z if abs(delta(o.tc,p,h.e))>.25*h.d]
        rows.append(dict(tic=t,j=j,p=p,missing=len(lost),missed=sum(evaluate(w,h.rate)['delta']for w in lost),
            extra=len(more),ll=sum(v['delta']for v in more),low=sum(v['low']for v in more)))
    x=pd.DataFrame(rows)
    x.to_csv(U/f'alias_{t}.csv',index=False)
    pd.DataFrame(tab).to_csv(U/f'alias_visits_{t}.csv',index=False)
    print(x.head(9).round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    for t in map(int,sys.argv[1:]):alias(t)

