"""Weighted timing residual spectra. Use a floating linear ephemeris in every fit."""
from tt_roster import *
from scipy.stats import chi2
from scipy.optimize import minimize_scalar
def prepare(rows,prefix='',mask=None):
    cols={'':['dt','err'],'raw':['sap_dt','sap_err'],'line':['lin_dt','lin_err']}[prefix]
    n,y,s,sec=np.array([[float(x[k])for k in ['cycle',*cols,'sec']]for x in rows]).T
    if mask is not None:n,y,s,sec=[q[mask]for q in [n,y,s,sec]]
    s=np.maximum(s,.5)
    return base(n,y,s,sec)
def base(n,y,s,sec):
    x=np.column_stack([np.ones(len(n)),(n-n.mean())/np.ptp(n)])
    A=x/s[:,None];iC=np.linalg.inv(A.T@A);H=A@iC@A.T
    z=y/s;trend=H@z;r=z-trend
    return dict(n=n,y=y,s=s,U=A,normal=iC,hat=H,sd=np.sqrt(np.maximum(.05,1.-np.diag(H))),r=r,trend=trend*s,chi=r@r,sec=sec,span=np.ptp(n))
def waves(b,frequency):
    f=np.atleast_1d(frequency);a=f[:,None]*2.*math.pi*b['n'][None,:]
    # Weighted Frisch-Waugh projection. Residualize against the linear clock.
    def proj(v):
        w=v/b['s'];return w-((w@b['U'])@b['normal'])@b['U'].T
    u,v=proj(np.sin(a)),proj(np.cos(a))
    a1=np.sum(u*u,axis=1);a2=np.sum(v*v,axis=1);a12=np.sum(u*v,axis=1)
    mx=np.maximum(a1,a2);ok=(a1*a2-a12*a12)>np.maximum(1.e-10*mx*mx,1.e-28)
    b1=u/np.sqrt(np.maximum(a1[:,None],1.e-25))
    v2=v-b1*np.sum(b1*v,axis=1)[:,None]
    b2=v2/np.sqrt(np.maximum(np.sum(v2*v2,axis=1)[:,None],1.e-25))
    return b1*ok[:,None],b2*ok[:,None]
def gain(b,f):
    a,d=waves(b,f);return (a@b['r'])**2+(d@b['r'])**2
def fit(b,f):
    arg=2.*math.pi*f*b['n'];X=np.column_stack([b['U'],np.sin(arg)/b['s'],np.cos(arg)/b['s']])
    coef=np.linalg.lstsq(X,b['y']/b['s'],rcond=None)[0];r=b['y']/b['s']-X@coef
    return float(b['chi']-r@r),float(np.hypot(*coef[-2:])),float(math.atan2(coef[-1],coef[-2])),r
def spectrum(b,oversample=12):
    width=1./(oversample*b['span']);grid=np.arange(6*width,.5-width*.1,width)
    v=gain(b,grid);best=[];held=set()
    for i in np.argsort(-v):
        c=grid[i]
        if any(abs(c-q)<.60/b['span']for q in held):continue
        result=minimize_scalar(lambda x:-gain(b,x)[0],bounds=(max(1.e-8,c-width),min(.5-1.e-8,c+width)),method='bounded',options={'xatol':1e-12})
        f=result.x
        if any(abs(f-q)<.60/b['span']for q in held):continue
        g,amp,phi,_=fit(b,f)
        held.add(f);best.append(dict(freq=f,improve=g,amp_min=amp,phi=phi))
        if len(best)>=8:break
    return np.unique(np.r_[grid,[q['freq']for q in best]]),sorted(best,key=lambda q:-q['improve'])
def null(b,f,v,seed,draws):
    n=b['n'];rng=np.random.default_rng(seed);ids=np.unique(b['sec'],return_inverse=True)[1]
    flips=2.*rng.integers(2,size=(len(n),draws),dtype=np.int8)-1.
    sec=2.*rng.integers(2,size=(1+max(ids),draws),dtype=np.int8)[ids,:]-1.
    A=np.column_stack([flips,sec])*(b['r']/b['sd'])[:,None]
    high=np.zeros(A.shape[1])
    for idx in range(0,len(f),192):
        w1,w2=waves(b,f[idx:idx+192])
        z=(w1@A)**2+(w2@A)**2
        high=np.maximum(high,z.max(axis=0))
    rates=[float((1+sum(q>=v))/(1+draws))for q in np.split(high,2)]
    return rates
def run():
    terms=read(V/'fits.csv');picks=defaultdict(list)
    for x in gzrows(V/'events.csv.gz'):
        if int(x['strict']):picks[x['id']].append(x)
    summary=[];sub=[]
    for r in terms:
        rows=picks[r['id']]
        if len(rows)<6:continue
        b=prepare(rows);raw=prepare(rows,'raw');aff=prepare(rows,'line')
        f,best=spectrum(b);q=best[0]
        a=float(r['period']);freq=q['freq']
        for i,z in enumerate(best):
            sub.append(dict(id=r['id'],tic=r['tic'],name=r['name'],index=i,**z,variation_day=a/z['freq']))
        loo=np.array([gain(prepare(rows,mask=np.arange(len(rows))!=j),freq)[0]for j in range(len(rows))])
        p1,p2=null(b,f,q['improve'],440271+int(r['id'][2:]),511)
        rawgain,ra,phir,_=fit(raw,freq);afgain,aa,phia,_=fit(aff,freq)
        dd=dict(id=r['id'],tic=r['tic'],name=r['name'],status=r['status'],n=len(rows),nsec=len(set(b['sec'])),span=b['span'],chi=b['chi'],dof=len(rows)-2,p_flat=chi2.sf(b['chi'],len(rows)-2),worst=max(abs(b['r'])),best_freq=freq,ttv_period=a/freq,improve=q['improve'],amplitude=q['amp_min'],phase=q['phi'],loo=min(loo),raw=rawgain,raw_align=np.cos(phir-q['phi']),line=afgain,line_align=np.cos(phia-q['phi']),event_null=p1,sector_null=p2)
        summary.append(dd)
        print(dd['name'],dd['n'],*[round(dd[k],4)for k in ['chi','improve','loo','ttv_period','amplitude','event_null','sector_null']],flush=True)
    summary.sort(key=lambda r:-r['improve'])
    write(V/'timing.csv',summary);write(V/'alternates.csv',sub)
if __name__=='__main__':run()
