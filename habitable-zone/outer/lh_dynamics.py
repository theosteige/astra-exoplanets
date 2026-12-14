"""Known dynamics diagnostic on the discovery epoch set. No RV or image input."""
from lh_model import *
from scipy.stats import chi2
import ctypes as ct,tempfile,os,subprocess
from pathlib import Path
ROOT=Path('.').resolve()
START=1840.;END=3722.;STAR=.538;PL='bcde'
def compile_solver(scratch):
    target=Path(scratch).resolve()/'orbits.so'
    assert target.is_relative_to(ROOT)
    subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared','lh_orbits.cpp','-o',str(target)],check=True,env=dict(os.environ,TMPDIR=str(target.parent),CLANG_MODULE_CACHE_PATH=str(target.parent/'clang')))
    fun=ct.CDLL(str(target)).transit
    ptr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    fun.argtypes=[ct.c_int,ct.c_double,ct.c_double,ptr,ct.c_int,ptr];fun.restype=ct.c_int
    return fun
def params():
    return np.array([[ORBIT[k],T0[k]-START,PLANETS[k]['pl_bmasse']/STAR/332946.,PLANETS[k]['pl_orbeccen'],np.radians(PLANETS[k]['pl_orblper'])]for k in PL])
def integrate(fun,p0,step,loops=2):
    p=np.ascontiguousarray(p0).copy()
    for j in range(loops+1):
        t=np.full((len(p),1000),np.nan)
        status=fun(len(p),step,END-START,p,t.shape[1],t)
        if status:raise ValueError('dynamical integration failed '+str(status))
        out={}
        for i,k in enumerate(PL):
            v=t[i][np.isfinite(t[i])];n=np.rint((v-p0[i,1])/p0[i,0])
            if len(v)<5 or np.any(np.diff(n)!=1.):raise ValueError('cycle ambiguity')
            e=(v-p0[i,1]-p0[i,0]*n)*1440.
            b,a=np.polyfit(n,e,1)
            p[i,0]-=b/1440.;p[i,1]-=a/1440.
            out[k]={int(u):h-a-b*u for u,h in zip(n,e)}
    return out
def parsets():
    p=params()
    for name,use in [('kepler',False),('published',True),('circular',True),('aligned',True),('cold',True)]:
        q=p.copy()
        if not use:q[:,2]=0.
        if name=='circular':q[:,3]=0.
        if name=='aligned':q[1:3,4]=np.radians(265.)
        if name=='cold':q[:,3]*=.15
        yield name,q
def samples():
    a=read(P/'events.csv')
    lookup={(x['planet'],int(x['n']),x['variant']):x for x in a}
    sets={}
    for k in PL:
        rows=[x for x in a if x['planet']==k and x['variant']=='main'and int(x['basic'])]
        ns=np.array([int(x['n'])for x in rows])
        def get(name,v='main'):
            return np.array([float(lookup[k,n,v][name])for n in ns])
        y=get('mean');s=get('sd')
        # Linearize the common duration nuisance and propagate a shared one-sigma prior.
        dd=(get('mean','long')-get('mean','short'))*(PLANETS[k]['pl_trandurerr1']/PLANETS[k]['pl_trandur'])/.12
        differ=get('mean','other')-y
        base=np.diag(s*s)
        geom=base+np.outer(dd,dd)
        stress=geom+np.diag(2.**2+.5*differ**2)
        for name in ['main','width','stress','other','low','red','short','long','strong']:
            if name=='main':m,C=y,base
            elif name=='width':m,C=y,geom
            elif name in ('stress','strong'):m,C=y,stress
            else:m,C=get('mean',name),np.diag(get('sd',name)**2)
            take=np.array([bool(int(x['strong']))or name!='strong'for x in rows])
            if take.sum()>=3:sets[k,name]=(ns[take],m[take],C[np.ix_(take,take)])
        for i,n in enumerate(ns):
            keep=ns!=n
            sets[k,'omit_'+str(n)]=(ns[keep],y[keep],stress[np.ix_(keep,keep)])
    return sets
def specific(z,times=None):
    n,m,C=z
    if times is not None:m=m-np.array([times[int(i)]for i in n])
    A=np.column_stack((n*0+1.,n));W=np.linalg.inv(C);b=np.linalg.solve(A.T@W@A,A.T@W@m)
    r=m-A@b
    return dict(nobs=len(n),chi2=float(r@W@r),dof=len(n)-2,offset=b[0],delta_period=b[1],span=np.ptp(r))
def columns(data,times,mode='stress'):
    out={}
    for k in PL:
        t=times[k]if times is not None else None
        q=specific(data[k,mode],t)
        out[k+'_chi2']=q['chi2'];out[k+'_span_all']=0. if t is None else np.ptp(list(t.values()))
    out['total']=sum(out[k+'_chi2']for k in PL)
    return out
def solve_all(f):
    sets=samples();rows=[];witness=[];outer=[];checks=[]
    for (k,case),z in sets.items():
        a=specific(z)
        rows.append(dict(planet=k,case=case,**a,tail=chi2.sf(a['chi2'],a['dof'])))
    write(P/'linear.csv',rows)
    step=.05
    for name,q in parsets():
        sim=integrate(f,q,step)
        fine=integrate(f,q,step*.5)
        diff=max(abs(v-fine[k][n])for k in PL for n,v in sim[k].items())
        assert diff<.01
        checks.append(dict(example=name,max_step_diff_min=diff,**columns(sets,sim)))
    write(P/'steps.csv',checks)
    rng=np.random.default_rng(1903);p=params();base=np.zeros((4,5))
    def draw(j):
        s=rng.normal(STAR,.039)
        q=p.copy()
        for i,k in enumerate(PL):
            q[i,2]=max(.5,rng.normal(PLANETS[k]['pl_bmasse'],PLANETS[k]['pl_bmasseerr1']))/332946./s
        # Nonposterior draws including a low-e group and a family close to
        # cancellation of the first-order 2:1 resonant eccentricity term.
        q[:,3]=rng.uniform(0.,.025,4)
        q[:,4]=rng.uniform(0.,2.*np.pi,4)
        if j%2==1:
            q[2,3]=rng.uniform(.025,.15);q[2,4]=rng.normal(np.radians(233.),.55)
            q[1,3]=q[2,3]*rng.uniform(.26,.52);q[1,4]=q[2,4]+rng.normal(0.,.2)
        return q,s
    for j in range(241):
        if j==0:q=p.copy();q[:,3]=0.;s=STAR
        else:q,s=draw(j)
        out=integrate(f,q,step)
        vals=columns(sets,out)
        if j==0 or vals['total']<best:best=vals['total'];base=q.copy();base_m=s;bid=j;baseline=out
        witness.append(dict(trial=j,stellar_mass=s,**{k+'_'+a:q[i,l]*(332946*s if l==2 else 1.)for i,k in enumerate(PL)for l,a in [(2,'Earth_mass'),(3,'ecc'),(4,'omega_rad')]},**vals))
    write(P/'known.csv',witness)
    print('Best illustrative known-planet model',bid,best,flush=True)
    # Compare perturbations on the same four known planets, allowing a new
    # ephemeris for each in every case. No stability or posterior inference.
    for period in (33.,36.1,37.9,39.3,41.,43.5,44.5,48.,54.,58.2,59.7,66.,73.,85.,117.,149.,165.):
        for mass in (3.,10.):
            for j in range(12):
                phase=(j+.25)/12
                q=np.vstack((base,[period,period*phase,mass/(332946*base_m),0.,0.]))
                row=dict(base_id=bid,period=period,mass=mass,phase=phase)
                try:
                    out=integrate(f,q,step);vals=columns(sets,out)
                except (ValueError,KeyError)as exc:
                    outer.append(dict(**row,status='missing cycle '+str(exc) if isinstance(exc,KeyError)else str(exc),gain='',e_additional_25_minus_24='',e_expected_gain='',**{k:''for k in columns(sets,baseline)}))
                    continue
                delta={n:v-baseline['e'][n]for n,v in out['e'].items()}
                z=sets['e','stress'];n=z[0];v=np.array([delta[int(i)]for i in n])
                expected=specific((n,v,z[2]))
                outer.append(dict(**row,status='ok',gain=best-vals['total'],
                                    e_additional_25_minus_24=delta[25]-delta[24],e_expected_gain=expected['chi2'],**vals))
    write(P/'experiments.csv',outer)
    print('rejected',sum(x['status']!='ok'for x in outer))
    outer=[x for x in outer if x['status']=='ok']
    print('Max exploratory gain',max(x['gain']for x in outer),'e n25-n24 max shift',max(abs(x['e_additional_25_minus_24'])for x in outer),flush=True)
def run():
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.lh-orbits-')as w:solve_all(compile_solver(w))
if __name__=='__main__':run()
