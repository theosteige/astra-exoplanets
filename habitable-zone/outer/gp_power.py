"""Optimistic calendar-only sensitivity. Uses no RV or uncertainty from any time series."""
from gp_calendar import *
from scipy.special import ndtr
from scipy.stats import ncx2
PLO,PHI=30.20609558358476,108.98375157925473
def amp(period,mass,mstar=.496):
    return .08946*mass*(365.25/np.asarray(period))**(1./3.)*mstar**(-2./3.)
def wave(t,p):
    a=(t-2458800.)*(2.*np.pi/p)
    return np.column_stack([np.cos(a),np.sin(a)])
def dates(rows,role):
    group=defaultdict(list)
    for r in rows:
        if r['role']==role:group[(r['arm'],int(r['night']))].append(num(r['jd']))
    v=sorted((np.mean(t),a)for (a,_),t in group.items())
    return np.array([t for t,a in v]),np.array([a for t,a in v])
def basis(t,a,role,method):
    s=(t-np.mean(t))/np.ptp(t)
    X=[np.asarray(a==k,float)for k in sorted(set(a))]
    if role=='D':
        X.extend(wave(t,p)for p in (1940.,5750.,970.,2875.))
        X.append(s)
    else:X.extend((s,s*s))
    if method=='low':return np.column_stack(X)
    for p in (40.45,20.225):
        W=wave(t,p)
        if method=='full'and role=='D':
            X.extend(W*np.reshape(a==k,(-1,1))for k in sorted(set(a)))
        else:X.append(W)
    if method=='full':
        if role=='R':X.append(s**3)
        for p in (35.46572651,30.5554683):X.append(wave(t,p))
    return np.column_stack(X)
def geometry(t,a,role,method,p,factor):
    X=basis(t,a,role,method)/factor[:,None]
    U,b,_=np.linalg.svd(X,full_matrices=False);U=U[:,b>b[0]*1.e-10]
    phases=np.arange(32)*(np.pi/32)
    c=np.stack([np.cos(phases),np.sin(phases)])
    allow=[]
    for P in p:
        W=wave(t,P)/factor[:,None]
        allow.append(np.linalg.norm((W-U@(U.T@W))@c,axis=0))
    return np.array(allow),U.shape[1]
def tables():
    rows=read(CAL/'records.csv.gz')
    P=np.sort(1./np.linspace(1/PHI,1/PLO,511))
    info=[];curves=[]
    for role in ('D','R'):
        t,a=dates(rows,role)
        for meth in ('low','rotation','full'):
            for model in ('constant','relative')if role=='D'else ('constant',):
                scale={'V':1.35,'H':1.2,'Q':1.,'J':1.45,'K':2.}
                f=np.array([scale[k]if model=='relative'else 1. for k in a])
                geo,rank=geometry(t,a,role,meth,P,f)
                for y,g in zip(P,geo):
                    curves.append(dict(role=role,method=meth,noise=model,P=y,K_3=amp(y,3.),K_10=amp(y,10.),info10=np.quantile(g,.10),info50=np.median(g),info90=np.quantile(g,.90)))
                for noise in (1.5,2.,3.,4.):
                    for m in (3.,5.,8.,10.):
                        z=amp(P,m)[:,None]*geo/noise
                        threshold=5.3 if role=='D'else 3.5
                        hit=ncx2.sf(threshold**2.,2,z*z)if role=='D'else ndtr(z-threshold)
                        info.append(dict(role=role,method=meth,noise=model,arms=''.join(sorted(set(a))),n=len(t),baseline=np.ptp(t),rank=rank,sigma=noise,M=m,z10=np.quantile(z,.10),z50=np.median(z),z90=np.quantile(z,.90),above=np.mean(z>=threshold),hit=np.mean(hit),threshold=threshold))
    return {'power.csv':info,'shape.csv.gz':curves}
def main():
    d=tables()
    for k,rows in d.items():
        if (CAL/k).exists():raise ValueError('existing')
        write(CAL/k,rows)
    for r in d['power.csv']:
        if r['noise']==('constant'if r['role']=='R'else'relative')and r['sigma']in (2.,3.)and r['method']in ('rotation','full'):
            print(r['role'],r['method'],r['sigma'],r['M'],*[round(r[k],2)for k in ('z10','z50','z90','hit')])
if __name__=='__main__':main()
