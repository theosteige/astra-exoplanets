"""Premeasurement power on unique observatory nights. Retain failed severe-calendar fits."""
from xr_overlap import *
from scipy.linalg import solve_triangular
OUT=XR/'sensitivity'
Y=365.2568983
P0={'164':(1207.,75.74,12.458,41.763,42.3,21.15),'994':(17.0503,95.233,43.65,21.825,3500.)}
SIG={'K':3.0,'J':1.85,'A':2.4,'H':1.7,'N':1.7}
def domains():
    rows=read(XR/'orbits.csv');s=read(XR/'stars.csv')
    return {str(i):(*domain(next(r for r in s if r['hostname']==n),rows),num(next(r for r in s if r['hostname']==n)['st_mass']))for i,n in zip((164,994),PRIMARY)}
def plan_rows(d):
    gs={};blocks=defaultdict(list)
    for r in d['guards.csv.gz']:
        gs[r['host'],r['key']]=r;blocks[(r['host'],r['night'])].append(r)
    out=[]
    for z in d['roles.csv.gz']:
        r=z.copy();old=r['role']
        f={'unshared_reserve':0,'unshared_all':0,'shared_xr':0}
        if r['arm']=='N':
            g=gs[r['host'],r['recno']]
            if abs(g['bjd']-r['bjd'])>1.e-9:raise ValueError('night')
            f.update(unshared_reserve=g['unshared_reserve'],unshared_all=g['unshared_all'],shared_xr=int(min(w['other_host']for w in blocks[r['host'],r['night']])<=TAU))
            if f['shared_xr']and old=='R':r['role']='X';r['exclusion']='overlap with other XR HARPS-N target within 1.02 d'
        out.append(dict(**r,**f,preliminary=old))
    for r in out:
        if r['role']=='R'and any(v['host']!=r['host']and v['arm']=='N'and abs(r['bjd']-v['bjd'])<=TAU for v in out):raise ValueError('cross-source')
    return out
def nightly(rows,h,tag):
    b=defaultdict(list)
    for r in rows:
        if r['host']!=h or tag[0]!=r['role']or(tag=='R_prior'and not r['unshared_reserve'])or(tag=='R_clean'and not r['unshared_all']):continue
        if tag=='D_modern'and r['arm']=='K':continue
        if tag=='D_hires'and r['arm']not in ('K','J'):continue
        b[(r['arm'],r['night'])].append(r['bjd'])
    return sorted([dict(host=h,role=tag,arm=a,night=n,bjd=float(np.mean(t)),n=len(t))for (a,n),t in b.items()],key=lambda v:v['bjd'])
def ph(t,p):
    w=2.*np.pi*(t-2458000.)/p;return np.column_stack([np.cos(w),np.sin(w)])
def design(t,labels,h,model):
    u=(t-np.mean(t))/max(1.,np.ptp(t));terms=[u]+[(labels==k)*1. for k in sorted(set(labels))]
    if model=='transfer':return np.column_stack(terms)
    pp=list(P0[h])
    if model=='activity'and h=='164':pp.remove(41.763)
    if model=='hard':
        pp+=[Y,603.5,37.87,41.763/2.] if h=='164'else [Y,95.233/2.,17.0503/2.,1750.,41.15]
        terms.extend([u*u, *[u*(labels==k)for k in sorted(set(labels))[1:]]])
    return np.column_stack(terms+[ph(t,p)for p in pp])
def covariance(t,labels,m):
    w=np.array([SIG[k]for k in labels]);n=len(t)
    if m=='stress':w[:]=2.5
    if m=='ideal':w[:]=1.7
    a=np.diag(w*w)
    if m=='red':
        d=abs(t[:,None]-t)
        a+=.75**2*np.exp(-d/10.)+.55**2*np.exp(-d/63.)
    return a
def summary(rows):
    out=[];flag=[];nights=[];domains0=domains()
    for h in ('164','994'):
        a,b,m=domains0[h]
        periods=np.geomspace(a,b,489);levels=.08946*(periods/Y)**(-1./3.)*m**(-2./3.)
        angle=np.arange(48)*np.pi/48.;c=np.cos(angle);s=np.sin(angle)
        for arm in ('D','D_modern','D_hires','R','R_prior','R_clean'):
            group=nightly(rows,h,arm);nights.extend(group)
            t=np.array([z['bjd']for z in group]);labels=np.array([z['arm']for z in group]);n=len(group)
            trial=np.column_stack([ph(t,p)for p in periods])
            for method in ('base','hard','transfer','activity'):
                if method=='transfer'and arm[0]=='D':continue
                if method=='activity'and h!='164':continue
                x=design(t,labels,h,method)
                for mod in ('white','red','ideal','stress'):
                    if method in ('activity','hard')and mod not in ('white','red'):continue
                    C=covariance(t,labels,mod);L=np.linalg.cholesky(C)
                    W=lambda v:solve_triangular(L,v,lower=True,check_finite=True)
                    X=W(x);rank=np.linalg.matrix_rank(X);dof=n-rank
                    meta=dict(host=h,group=arm,nobs=sum(z['n']for z in group),n=n,nights=len(np.unique([z['night']for z in group])),baseline=np.ptp(t),method=method,noise=mod,rank=rank,dof=dof)
                    if dof<=8 or rank<x.shape[1]:
                        flag.append(dict(**meta,reason='insufficient degrees of freedom or deficient rank'))
                        continue
                    q=np.linalg.qr(X,mode='reduced')[0];A=W(trial);A-=q@(q.T@A);d,e=A[:,0::2],A[:,1::2]
                    z2=(np.sum(d*d,axis=0)[:,None]*c*c+np.sum(e*e,axis=0)[:,None]*s*s+2.*np.sum(d*e,axis=0)[:,None]*c*s)
                    if np.min(z2)<-1.e-8:raise ValueError('negative quadratic')
                    scale=np.sqrt(np.maximum(0.,z2))*levels[:,None];bound=5.3 if arm[0]=='D'else 3.5
                    for planet in (3.,8.,10.):
                        z=planet*scale
                        out.append(dict(**meta,planet=planet,K50=np.median(levels)*planet,z10=np.quantile(z,.1),z50=np.median(z),z90=np.quantile(z,.9),favorable=np.mean(z>=bound),threshold=bound))
    return {'power.csv.gz':out,'failed.csv':flag,'night_masks.csv.gz':nights,'plan.csv.gz':rows}
def show(d):
    for r in d['power.csv.gz']:
        if r['planet']==10 and r['group']in ('D','R','R_prior','R_clean')and r['method']=='base'and r['noise']in ('white','red'):
            print(r['host'],r['group'],r['noise'],r['nobs'],r['n'],r['nights'],np.round([r['z10'],r['z50'],r['z90'],r['favorable']],3))
    print('failed',len(d['failed.csv']),'models',len(d['power.csv.gz']))
def compare(d):
    for f,rows in d.items():
        if canonical(rows)!=read(CAL/f):raise ValueError('timing replay '+str(f))
def run():
    room();d=build(dates());compare(d);data=summary(plan_rows(d));show(data)
    if OUT.exists():raise ValueError('advanced')
    room();OUT.mkdir()
    for k,rows in data.items():write(OUT/k,rows)
if __name__=='__main__':run()
