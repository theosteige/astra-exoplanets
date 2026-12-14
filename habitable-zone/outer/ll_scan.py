"""LHS 3154 blinded discovery screen. Signed period search and raw local refits."""
from ll_fetch import *
from nv_roster import hz
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter
from scipy.special import ndtr

STAR=(.1405,.1118,2861.)
BOUND=hz(*STAR)
PB=3.71778
WIDTH=np.array([.45,.58,.74,.92,1.12,1.36,1.65])/24.
K=48
MINS=4.
TICK=MINS/1440.
TRACE=['pdc','sap','sky','x','y']

def mad(a):
    return 1.4826022185*np.median(np.abs(a-np.median(a)))

def bin4(x,A):
    good=(A['QUALITY']==0)&np.logical_and.reduce([np.isfinite(A[k]) for k in TERMS[:-1]])
    t=A['TIME'][good];grid=np.floor((t-t[0])/TICK+.01).astype(int)
    if t.size<1000 or np.any(np.diff(t)<=0):raise ValueError('times')
    _,j,n=np.unique(grid,return_inverse=True,return_counts=True)
    combine=lambda u:np.bincount(j,weights=u)/n
    v=dict(t=combine(t),sector=x['sector'])
    for k,name in zip(['PDCSAP_FLUX','SAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2'],TRACE):
        a=combine(A[k][good].astype(float));scale=np.median(a)if name in ('pdc','sap')else 1.
        if scale<=0:raise ValueError('normalization')
        v[name]=(a-np.median(a))/scale
    return v

def prep(v):
    t=v['t'];y=v['pdc'];v['floor']={}
    for k in TRACE:
        v['floor'][k]=max(1e-11,mad(np.diff(v[k])[np.diff(t)<1.6*TICK])/np.sqrt(2.))
    # BLS alone uses a symmetric 0.7-day median trend and 6-MAD symmetric winsorization.
    trend=np.empty_like(y)
    for J in np.split(np.arange(t.size),np.nonzero(np.diff(t)>.095)[0]+1):
        width=min(251,2*(len(J)//2)+1)
        trend[J]=median_filter(y[J],size=width,mode='nearest')
    v['trend']=trend
    s=max(v['floor']['pdc'],mad(y-trend));v['scatter']=s
    v['flat']=np.clip(y-trend,-6*s,6*s)
    return v

def pool(vs):
    out=np.column_stack([np.concatenate([v[k] for v in vs])for k in ('t','flat')]+[np.concatenate([np.full(v['t'].size,v['scatter'])for v in vs])])
    if not np.all(np.diff(out[:,0])>0.):raise ValueError('sectors')
    return out.T

def bls(t,y,dy,sign,keep=K):
    lo,_,_,hi=BOUND
    span=np.ptp(t);df=.15*WIDTH.min()/(hi*span)
    f=np.linspace(1./hi,1./lo,int(np.ceil((1./lo-1./hi)/df))+1)
    period=1./f
    b=BoxLeastSquares(t,sign*y,dy).power(period,WIDTH,oversample=5,objective='snr',method='fast')
    trials=int(np.sum(np.ceil(period/(WIDTH.min()/5.))+2))*len(WIDTH)
    selected=[];freq=[]
    for j in np.argsort(-b.power,kind='stable'):
        if not np.isfinite(b.power[j])or any(abs(f[j]-u)*span<.035 for u in freq):continue
        selected.append(dict(rank=len(selected)+1,sign=sign,period=float(b.period[j]),epoch=float(b.transit_time[j]),duration=float(b.duration[j]),bls=float(b.depth_snr[j])))
        freq.append(f[j])
        if len(selected)==keep:break
    return selected,dict(periods=len(period),templates=trials,df=float(f[1]-f[0]))

def trap(x):
    return np.clip((.5-np.abs(x))/.13,0.,1.)

def local(v,c,h):
    t=v['t'];i,j=np.searchsorted(t,[c-1.6*h,c+1.6*h]);u=(t[i:j]-c)/h
    if j-i<15:return
    inside=np.flatnonzero(abs(u)<=.5)
    if len(inside)<max(4,math.floor(.65*h/TICK))or np.sum(u<-.65)<4 or np.sum(u>.65)<4:return
    if min(abs(u))>.21 or np.max(np.diff(u[inside]))*h>max(.32*h,2.2*TICK):return
    x=np.column_stack([np.ones_like(u),u,-trap(u)])
    w=np.linalg.solve(x.T@x,x.T)
    a=np.column_stack([v[k][i:j]for k in TRACE]);coef=w@a;res=a-x@coef
    # Conservative depth errors, local residuals plus non-overlapping 12-minute residual clusters.
    sigma0=np.array([v['floor'][k]for k in TRACE])
    white=np.maximum(sigma0,np.std(res,axis=0,ddof=3))*np.linalg.norm(w[-1])
    clustered=np.maximum.reduce([np.linalg.norm(np.add.reduceat(w[-1,:,None]*res,
                np.r_[0,np.arange(off,len(u),3)],axis=0),axis=0) for off in (1,2,3)])
    err=np.maximum(white,clustered)
    return dict(btjd=float(c),sector=v['sector'],n=len(inside),**{k:float(r)for k,r in zip(TRACE,coef[-1])},**{k+'_err':float(r)for k,r in zip(TRACE,err)})

def events(vs,p,c,h):
    a=[]
    for v in vs:
        i=math.ceil((v['t'][0]-c)/p);j=math.floor((v['t'][-1]-c)/p)
        for k in range(i,j+1):
            f=local(v,c+k*p,h)
            if f:a.append(dict(cycle=k,**f))
    return a

def joint(a,key='pdc'):
    if not a:return 0.,np.inf,0.
    d=np.array([r[key]for r in a]);s=np.array([r[key+'_err']for r in a]);w=1./s**2
    w=np.minimum(w,2.*np.median(w))
    value=np.average(d,weights=w);err=np.linalg.norm(w*s)/w.sum()
    return float(value),float(err),float(value/err)

def score(vs,peak):
    p,c,h,s=[peak[k]for k in ['period','epoch','duration','sign']]
    a=events(vs,p,c,h);other=events(vs,p,c+.5*p,h)
    d,e,z=joint(a)
    ev,od=[joint([u for u in a if u['cycle']%2==k])for k in range(2)]
    zo=(ev[0]-od[0])/np.hypot(ev[1],od[1])
    loo=min([s*joint(a[:j]+a[j+1:])[2]for j in range(len(a))],default=0.)
    sec=[s*joint([r for r in a if r['sector']==k])[2]for k in sorted({r['sector']for r in a})]
    single=[s*r['pdc']/r['pdc_err']for r in a]
    # A known planet, sampled less than once per orbit, can mimic an integer multiple.
    ratio=p/PB;horizon=np.ptp([t for v in vs for t in [v['t'][0],v['t'][-1]]])
    alias=abs(p-round(ratio)*PB)*horizon/p<1.5*h
    result=dict(**peak,n=len(a),npos=sum(t>1 for t in single),nsector=len(sec),minsector=min(sec,default=0.),
        ppm=d*1e6,err_ppm=e*1e6 if a else None,z=s*z,sap_z=s*joint(a,'sap')[2],sec_z=s*joint(other)[2],
        odd_z=float(zo),drop=loo,max_event=max(single,default=0.),max_aux=max(abs(joint(a,k)[2]) for k in TRACE[2:]),
        ratio_b=float(ratio),alias_b=bool(alias),radius=float(STAR[0]*109.076*np.sqrt(max(s*d,0.))))
    return result,a

def clean(r,trials):
    conditions=dict(events=r['npos']>=3,visits=r['nsector']==2 and r['minsector']>1.,strong=r['z']>=7.5,
             loo=r['drop']>=4.,multiple=trials*ndtr(-r['z'])<.01,matched_sap=r['sap_z']>=2.5,
             parity=abs(r['odd_z'])<3.5,secondary=r['sec_z']<3.5,aux=r['max_aux']<4.5,
             size=0.<r['radius']<=2.5,prior=not r['alias_b'])
    return [k for k,ok in conditions.items()if not ok]

def screen(vs):
    t,y,dy=pool(vs);allfits=[];audit={};grids=[]
    for s in [1,-1]:
        selected,grid=bls(t,y,dy,s);grids.append(grid)
        for k in selected:
            r,a=score(vs,k);allfits.append(r);audit[str(s)+'_'+str(k['rank'])]=a
    if grids[0]!=grids[1]:raise ValueError('search symmetry')
    allfits.sort(key=lambda q:-q['z']);nt=sum(k['templates']for k in grids)
    for r in allfits:
        r['reasons']=','.join(clean(r,nt))
        r['gaussian_bound']=float(min(1.,nt*ndtr(-r['z'])))
    bright=max([r['z']for r in allfits if r['sign']==-1 and not r['reasons']],default=0.)
    for r in allfits:
        r['bls_eligible']=bool(r['sign']==1 and not r['reasons'] and r['z']>bright)
    return allfits,audit,dict(per_sign=grids[0],signed_trials=nt,promotable=sum(r['bls_eligible']for r in allfits))

def synthetic():
    rng=np.random.default_rng(16063390);p=9.76341;c=2.7912;h=1.12/24.;d=(1.6/109.076/STAR[0])**2
    vs=[]
    for j in range(2):
        t=np.arange(27.*j+.5,27.*j+26.31,1./720.)
        t=t[((t%27.)<12.81)|((t%27.)>14.13)]
        pdc=rng.normal(0,.0035,t.size)+.001*np.sin(t*2.)-d*trap(((t-c+p/2.)%p-p/2.)/h)
        A={k:rng.normal(0.,.01,t.size)for k in TERMS}
        A.update(TIME=t,QUALITY=np.zeros(t.size),PDCSAP_FLUX=1.+pdc,SAP_FLUX=1.+pdc+rng.normal(0,.001,t.size))
        vs.append(prep(bin4(dict(sector=24+j),A)))
    a,b,g=screen(vs);w=a[0]
    if abs(w['period']-p)>.005 or not w['bls_eligible']:raise ValueError('synthetic recovery '+repr(w))
    rev=[prep({k:(-v[k]if k in ('pdc','sap')else v[k])for k in TRACE+['t','sector']})for v in vs]
    z,_=score(rev,dict(sign=-1,period=w['period'],epoch=w['epoch'],duration=w['duration']))
    if abs(z['z']-w['z'])>1e-8:raise ValueError('sign asymmetry')
    return dict(period=p,btjd=c,depth_ppm=d*1e6,found=w['period'],z=w['z'],mirror=z['z'],grid=g)

if __name__=='__main__':print(synthetic())
