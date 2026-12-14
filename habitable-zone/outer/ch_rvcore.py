"""Frozen signed RV pilot. Inputs are nightly velocity, epoch and uncertainty, in m/s and BJD TDB.
The statistics guard access to further work, and cannot by themselves validate any planet.
"""
from pathlib import Path
import json,math
from collections import defaultdict
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize_scalar
from scipy.special import ndtr
from ch_modes import M,TARGETS,star
T=406941612;G=178351350
KNOWN={T:(4.6780691,2458628.4061),G:(5.2354,None)}
MODELS={T:['base','activity','rotation_gp','eccentric_nuisance','short'],G:['base','activity','rotation_gp','eccentric_nuisance','short']}
SEED=55480917
def numbers(rows):
    a=[(x['group'],float(x['bjd']),float(x['rv']),float(x['err']))for x in rows]
    # Group-by-night and instrument without velocity clipping or sign-dependent choices.
    d=defaultdict(list)
    for g,t,v,e in a:
        if np.isfinite(t+v+e)and .005<e<100. and 2.4e6<t<2.5e6:d[g,int(math.floor(t))].append((t,v,e))
    out=[]
    for (g,n),data in d.items():
        t,v,e=np.array(data).T;w=1./e**2
        out.append((g,float(w@t/w.sum()),float(w@v/w.sum()),max(.20,float(1./np.sqrt(w.sum()))),len(t)))
    return sorted(out,key=lambda q:q[1])
def template(tic,t):
    z=np.loadtxt(M/f'{tic}_samples.csv',skiprows=1,delimiter=',')
    if z.shape!=(4096,7):raise ValueError('clock posterior')
    angle=2*np.pi*(t[:,None]-z[None,:,0])/z[None,:,1]
    return -np.sin(angle).mean(axis=1)
def nuisance(tic,t,group,mode,control=False):
    P,E=KNOWN[tic]
    cols=[(group==s).astype(float)for s in sorted(set(group))]
    if mode!='short':cols+=[(t-t.mean())/max(1.,np.ptp(t))]
    # Allow both quadratures for the known/disputed inner clock. Two harmonics for TOI-912 b.
    if not control:
        k=(2 if tic==T else 1)+(1 if mode=='eccentric_nuisance'else 0)
        cols+=[fn(j*2*np.pi*t/P) for j in range(1,k+1)for fn in (np.sin,np.cos)]
    if mode=='activity':
        if tic==T:cols+=[fn(j*2*np.pi*t/45.9)for j in (1,2)for fn in (np.sin,np.cos)]
        else:cols+=[fn(2*np.pi*t/365.2569)for fn in (np.sin,np.cos)]
    return np.column_stack(cols)
def fit(tic,night,mode='base',control=False,boot=False):
    group=np.array([r[0]for r in night]);t,y,e=np.array([r[1:4]for r in night]).T
    u=template(tic,t)
    if control:
        P,E=KNOWN[tic]
        if E is None:raise ValueError('no positive control ephemeris')
        u=-np.sin(2.*np.pi*(t-E)/P)
    X=nuisance(tic,t,group,mode,control)
    if len(t)<X.shape[1]+4:return None
    for g in sorted(set(group)):y[group==g]-=np.median(y[group==g])
    dt=np.abs(t[:,None]-t[None,:]);N=len(t)
    # A rotation-sensitive correlated model for TOI-912. For GJ160.2 use generic smooth red noise.
    if mode=='rotation_gp':
        if tic==T:K=.65*np.exp(-.5*(dt/85.)**2-2.*np.sin(np.pi*dt/45.9)**2)+.35*np.eye(N)
        else:K=.60*(1.+dt/12.)*np.exp(-dt/12.)+.40*np.eye(N)
    else:K=np.eye(N)
    def calc(logj,ret=False):
        j=math.exp(logj);L=cho_factor(np.diag(e**2)+j*j*K,check_finite=False)
        Z=cho_solve(L,np.eye(N),check_finite=False);A=Z@X
        H=X.T@A;B=np.linalg.pinv(H,rcond=1.e-11)
        Q=Z-A@B@A.T
        _,ld=np.linalg.slogdet(H)
        ll=-.5*(y@Q@y+2.*np.log(np.diag(L[0])).sum()+ld)
        if not ret:return -ll
        return Q,L,B@(A.T@y),j
    sol=minimize_scalar(calc,method='bounded',bounds=(-5.,math.log(150.)),options={'xatol':1.e-6})
    Q,L,beta,j=calc(sol.x,True);w=Q@u;den=float(u@w)
    if not den>1.e-10:return None
    k=float(w@y/den);sd=1./np.sqrt(den);q=k/sd
    h=star(tic);period=KNOWN[tic][0]if control else json.loads((M/f'{tic}_main.json').read_bytes())['quantiles']['period_d'][2]
    factor=(period/365.2568983)**(1./3.)*h.mass**(2./3.)/.08946
    ans=dict(n=N,terms=X.shape[1],jitter_ms=j,k_ms=k,err_ms=sd,z=q,opposite_z=-q,positive_ll=max(0.,q)**2/2,negative_ll=min(0.,q)**2/2,earth_mass=k*factor,mass_sd=sd*factor,upper_95=(k+1.64485362695*sd)*factor,analytic_one_sided=ndtr(-q))
    if boot:
        # Randomize entire nightly null residual signs at fixed physical observation times.
        # Scale remains frozen at the null estimate. This is a diagnostic, not a complete null calibration.
        rng=np.random.default_rng(SEED+tic)
        flips=rng.choice([-1.,1.],size=(8191,N))
        null=flips@((y-X@beta)*w/np.sqrt(den))
        ans.update(null_tries=len(null),null_ge=int((null>=q).sum()),null_le=int((null<=q).sum()),sign_flip_p=(1+int((null>=q).sum()))/(1+len(null)))
    return ans
def analyze(tic,rows,kind):
    nt=numbers(rows)
    result=dict(tic=tic,dataset=kind,exposures=len(rows),nights=len(nt),qualified=False)
    if len(nt)<10:return result
    fits={m:fit(tic,nt,m,boot=m=='base')for m in MODELS[tic]}
    result['models']=fits
    if not all(fits.values()):return result
    base=fits['base']
    result['positive_control']=fit(tic,nt,'base',control=True)if tic==T else None
    loo=[fit(tic,nt[:j]+nt[j+1:])for j in range(len(nt))]
    split=[fit(tic,half,'short')for half in (nt[:len(nt)//2],nt[len(nt)//2:])]
    result.update(leave_one_night_min_z=min((r['z']for r in loo if r),default=None),halves=split)
    result['qualified']=bool(kind in ['ESPRESSO_VIZIER','UVES'] and len(nt)>=20 and base['z']>=5 and base['sign_flip_p']<=.0005 and
        min(v['z']for v in fits.values())>=3.5 and base['upper_95']<=10. and all(x and x['k_ms']>0. for x in split)and
        all(x and x['z']>=3. for x in loo) and (tic!=T or result['positive_control']['z']>=3.))
    return result
def selfcheck():
    rng=np.random.default_rng(SEED)
    for tic in TARGETS:
        t=np.sort(rng.uniform(2457000.,2461000.,96));u=template(tic,t);p,e=KNOWN[tic]
        y=4*u+rng.normal(0.,.4,len(t))
        if e:y-=5*np.sin(2*np.pi*(t-e)/p)
        rows=[dict(group='fake',bjd=float(t0),rv=float(y0),err=.4)for t0,y0 in zip(t,y)]
        a=fit(tic,numbers(rows))
        for r in rows:r['rv']*=-1.
        b=fit(tic,numbers(rows))
        assert abs(a['k_ms']-4)<.3 and abs(a['z']+b['z'])<1.e-5 and a['z']>5.
        print(tic,round(a['k_ms'],4),round(a['z'],4),round(b['z'],4))
if __name__=='__main__':selfcheck()
