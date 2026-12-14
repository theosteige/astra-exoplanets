"""Try explanatory two-body families for TOI-6898 without claiming identifiability.
Use public CTOI reference epochs as loose in-sample constraints. No S1 exposures.
"""
from tx_rank import *
import ctypes,functools,subprocess
from scipy.optimize import least_squares
MASS=.63;MSTAR=MASS*332946.
@functools.lru_cache(None)
def library():
    dst=X/'pair.so';src=Path('tx_pair.cpp');cp=(X/'cc').resolve();cp.mkdir(exist_ok=True)
    if not dst.exists()or dst.stat().st_mtime<src.stat().st_mtime:
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-fPIC','-shared',str(src),'-o',str(dst)],env=dict(os.environ,TMPDIR=str(cp),CLANG_MODULE_CACHE_PATH=str(cp)),check=True)
    fun=ctypes.CDLL(str(dst.resolve())).pairs
    vec=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
    fun.argtypes=[ctypes.c_double]*8+[ctypes.c_int]*2+[vec]*3;fun.restype=ctypes.c_int
    return fun
def arrivals(p,steps=56,n=124):
    t1,p1,t2,p2,m1,m2,x,y,h,k=p
    e,w=math.hypot(h,k),math.atan2(k,h)
    if e>=.65 or math.hypot(x,y)>.65:raise ValueError('eccentric')
    E=math.atan2(-math.sqrt(1.-e*e)*math.sin(w),e+math.cos(w))
    lam=w+E-e*math.sin(E)-2.*math.pi*(t2-t1)/p2
    a=np.zeros(2*n+1);b=np.zeros_like(a)+np.nan;diag=np.zeros(2)
    code=library()(m1/MSTAR,m2/MSTAR,p2/p1,x,y,h,k,lam,n,steps,a,b,diag)
    if code:raise ValueError(str(code))
    return t1+(a+np.arange(-n,n+1))*p1,t1+b*p1,diag
def data():
    q=read(X/'both.csv');per=[];days=[];obs=[];sigma=[];bools=[]
    refs=json.loads((X/'metadata6898.json').read_bytes())['ephemerides']
    for j,(i,n) in enumerate([('TX073',100),('TX074',25)]):
        r=next(x for x in read(X/'fits.csv')if x['id']==i)
        p=float(r['period']);t=float(r['epoch_bjd'])-n*p-2457000.;per.extend([t,p])
        cc=refs[j];e=float(cc['epoch'])-2457000.;days.append(round((e-t)/p));obs.append(e);sigma.append(max(float(cc['epoch_error'])*1440.,5.));bools.append(j)
        for x in q:
            if x['id']==i and x['channel']=='pdc':
                days.append(n+int(x['cycle']));obs.append(float(x['epoch'])-2457000.);sigma.append(math.hypot(2.,float(x['sigma'])));bools.append(j)
    return np.array(per),np.array(days),np.array(obs),np.array(sigma),np.array(bools)
def scan(m1,m2,seed,trials=175):
    per,n,obs,sig,ids=data();mask=ids==0
    C=np.column_stack([mask,n*mask,~mask,n*(~mask)]).astype(float)
    proj=np.linalg.pinv(C/sig[:,None]);H=C@proj
    def evaluate(eve,steps=49,iterations=2):
        ex,ey,h,k=eve;a=(per[3]/per[1])**(2./3.)
        e1,e2=math.hypot(ex,ey),math.hypot(h,k)
        hill=.5*(1.+a)*((m1+m2)/(3.*MSTAR))**(1./3.)
        gap=(a*(1.-e2)-1.-e1)/hill
        apply=np.zeros(4);ini=np.r_[per,m1,m2,eve]
        for _ in range(iterations):
            ini[:4]=per+apply
            t,u,d=arrivals(ini,steps);model=np.where(mask,t[124+n],u[124+n])
            if not np.all(np.isfinite(model)):raise ValueError
            apply+=proj@((obs-model)/sig)
        resid=(model-obs)*1440./sig;resid-=H@resid/sig
        penalty=np.array([max(0.,3.4-gap)*6.,max(0.,e2-.43)*80.,max(0.,e1-.4)*90.])
        return np.r_[resid,penalty],ini,gap,float(d[0]/hill),model
    def objective(z):
        try:return evaluate(z,iterations=1)[0]
        except ValueError:return np.full(len(obs)+3,1.e5)
    rng=np.random.default_rng(seed);scores=[]
    for i in range(trials):
        a,b=rng.uniform(.0,.34,size=2);u,v=rng.uniform(-math.pi,math.pi,size=2)
        start=np.array([a*np.cos(u),a*np.sin(u),b*np.cos(v),b*np.sin(v)])
        r=objective(start);scores.append((float(r@r),i,start))
    results=[]
    for v,_,start in sorted(scores)[:2]:
        fit=least_squares(objective,start,bounds=(-.45,.45),diff_step=2.e-5,max_nfev=33,ftol=1.e-4,xtol=1.e-5)
        z=fit.x
        def actual(e):
            try:return evaluate(e,steps=72,iterations=3)[0]
            except ValueError:return np.full(len(obs)+3,1.e5)
        refine=least_squares(actual,z,bounds=(-.45,.45),diff_step=1.e-4,max_nfev=12,ftol=1.e-4,xtol=1.e-5)
        try:r,params,gap,sep,model=evaluate(refine.x,steps=136,iterations=7)
        except ValueError:continue
        results.append((float(r@r),params,gap,sep,model))
    if not results:return
    best=min(results,key=lambda q:q[0]);score,p,gap,sep,b=best
    x,y,d=arrivals(p,steps=196);pred=np.where(mask,x[124+n],y[124+n])
    dev=(pred-obs)*1440.;chi=np.sum((dev/sig)**2)
    info=dict(m1=m1,m2=m2,t1=p[0],p1=p[1],t2=p[2],p2=p[3],e1x=p[6],e1y=p[7],e2x=p[8],e2y=p[9],e1=math.hypot(p[6],p[7]),e2=math.hypot(p[8],p[9]),gap=gap,min_hill=sep,chi=chi,max_abs_min=max(abs(dev)),convergence_sec=max(abs(pred-b))*86400.)
    details=[dict(m1=m1,m2=m2,planet=j+1,cycle_n=k,prior=int(k<0),observed=t+2457000.,predicted=u+2457000.,resid_min=q,sigma_min=s)for j,k,t,u,q,s in zip(ids,n,obs,pred,dev,sig)]
    return info,details
def run():
    result=[];times=[]
    for i,mass in enumerate([5.,10.,20.,40.,80.,160.]):
        solution=scan(8.,mass,234750+i)
        if not solution:continue
        info,details=solution;times.extend(details);result.append(info)
        print('case',*[round(info[k],3)for k in ['m1','m2','e1','e2','gap','min_hill','chi','max_abs_min','convergence_sec']],flush=True)
        write(X/'pairs.csv',result);write(X/'pair_times.csv',times)
if __name__=='__main__':run()
