"""Newtonian TTV comparisons. Integrate in units of the inner semi-major axis."""
from tt_joint import *
import ctypes,subprocess,functools
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
MASS=.582584
SEM=332946.*MASS
P=16.2143217
@functools.lru_cache(None)
def library():
    dest=V/'orbit.so';src=Path('tt_orbit.cpp');cpath=(V/'compiler').resolve()
    if not dest.is_file()or dest.stat().st_mtime<src.stat().st_mtime:
        cpath.mkdir(exist_ok=True,parents=True)
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-shared','-fPIC',str(src),'-o',str(dest)],check=True,env=dict(os.environ,TMPDIR=str(cpath),CLANG_MODULE_CACHE_PATH=str(cpath)))
    C=ctypes.CDLL(str(dest.resolve())).transits
    C.argtypes=[ctypes.c_double]*8+[ctypes.c_int]*2+[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]*2
    C.restype=ctypes.c_int
    return C
def simulate(x,cycles,steps=66,inner=7.,diag=False):
    R,mass,ex,ey,h,k,l=x;n=int(max(abs(cycles)));idx=cycles.astype(int)+n
    out=np.empty(2*n+1);status=np.zeros(2)
    q=library()(inner/SEM,mass/SEM,R,ex,ey,h,k,l,n,steps,out,status)
    if q:raise ValueError(('unstable trajectory',q))
    t=out[idx]*(1440.*P)
    return (t,status)if diag else t
def check(x,count=12,inner=7.):
    # An independent DOP853 trajectory in Cartesian astrocentric coordinates.
    R,mass,ex,ey,h,k,l=x;m,q=inner/SEM,mass/SEM
    s=math.sqrt(1.-ex**2-ey**2);A=np.array([s*s/(1.+ex),0.])
    B=math.sqrt(1.+m)/s*np.array([-ey,1.+ex])
    e=math.hypot(h,k);w=math.atan2(k,h);u=l-w
    from scipy.optimize import brentq
    E=brentq(lambda v:v-e*math.sin(v)-u,u-1.1,u+1.1)
    r=(R*R*(1.+m+q)/(1.+m))**(1./3.)
    D=np.array([[math.cos(w),-math.sin(w)],[math.sin(w),math.cos(w)]])
    C=r*D@np.array([math.cos(E)-e,math.sin(E)*math.sqrt(1.-e*e)])+m/(1.+m)*A
    H=math.sqrt((1.+m+q)/r)/(1.-e*math.cos(E))*D@np.array([-math.sin(E),math.cos(E)*math.sqrt(1.-e*e)])+m/(1.+m)*B
    def rhs(t,Y):
        a,b,c,d=Y.reshape(4,2);inv=lambda r:r/(r@r)**1.5;x,y,z=inv(a),inv(c),inv(c-a)
        return np.r_[b,-(1.+m)*x+q*(z-y),d,-(1.+q)*y-m*(z+x)]
    def event(t,Y):return Y[1]
    per=2.*math.pi/math.sqrt(1.+m);tt=[]
    for dr in [-1,1]:
        event.direction=dr
        sol=solve_ivp(rhs,(0.,dr*(count+.30)*per),np.r_[A,B,C,H],method='DOP853',atol=2.e-13,rtol=2.e-13,events=event)
        arr=sol.t_events[0];arr=arr[abs(arr)>1.e-4];assert len(arr)==count
        tt.extend((arr/per-np.arange(1,count+1)*dr)*1440.*P)
    cc=np.r_[-np.arange(1,count+1),np.arange(1,count+1)]
    vals=[]
    for steps in [56,80,128,192]:
        sim=simulate(x,cc,steps,inner)
        M=np.stack([np.ones(len(cc)),cc],axis=1)
        err=sim-np.array(tt);w=err-M@np.linalg.lstsq(M,err,rcond=None)[0]
        vals.append(dict(steps=steps,interval=count,max_raw_sec=float(max(abs(err))*60.),max_detrended_sec=float(max(abs(w))*60.)))
    return vals
if __name__=='__main__':
    tests=[]
    for i,x in enumerate([[2.0279,3.,.029,-.022,.076,-.047,1.7],[2.958,8.,-.13,.11,.21,.03,1.7]]):
        arr=check(x);print(i,arr[-1],flush=True);assert arr[-1]['max_detrended_sec']<.5
        tests.extend(dict(test=i,**row)for row in arr)
    write(V/'orbit_check.csv',tests)
