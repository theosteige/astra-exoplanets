"""Direct N-body stress test of the transiting architecture under modest eccentricities.
Finite integrations do not prove stability. Samples are illustrative, not a stability posterior.
WHFast is used for regular integrations. The code stops near the first encounter or large drift.
"""
from hip_dynamics import *
from scipy.special import softmax
import warnings
DYN=DEST/'stability'
DYN.mkdir(exist_ok=True)
def model_of(label,i,seed):
    if label in ('nominal','nominal4'):
        keys=ORDER if label=='nominal4' else ORDER[1:]
        return predict(keys,[NOMASS[k] for k in keys],np.zeros((len(keys),2))),0
    code={'circ':478301,'low':478302,'low4':478303,'high':478304}[label]
    df=pool(code)
    if seed>=1970100:
        # A fixed deck for each group. Sampling without replacement within that group.
        idx=np.random.default_rng(20261213+code).permutation(len(df))[(seed-1970100)%1000]
    else:idx=int(np.random.default_rng(seed).integers(len(df)))
    a=df.iloc[idx]
    keys=ORDER if a.inner else ORDER[1:]
    vals=np.array([[a[k+'_h'],a[k+'_g']] for k in keys])
    return predict(keys,[a[k+'_M'] for k in keys],vals,ms=a.Ms,rs=a.Rs),int(a.id)
@lru_cache(None)
def pool(code):return pd.read_parquet(DEST/f'dyn_{code}.parquet')
def structure(s):
    orbs=s.orbits(primary=s.particles[0])
    a=np.array([o.a for o in orbs]);e=np.array([o.e for o in orbs])
    masses=np.array([s.particles[i+1].m for i in range(len(a))])
    hill=np.cbrt((masses[1:]+masses[:-1])/(3*s.particles[0].m))*.5*(a[1:]+a[:-1])
    sep=np.diff(a)/hill
    gap=(a[1:]*(1-e[1:])-a[:-1]*(1+e[:-1]))/hill
    return a,e,hill,sep,gap
def run_one(tag,num,seed,years=3000.,nstep=28.,chaos=True,keep=False):
    path=DYN/f'{tag}_{seed}_{years:g}_{nstep:g}_{int(chaos)}.json'
    if path.exists():return json.loads(path.read_text())
    tic=time.monotonic()
    m,j=model_of(tag,num,seed)
    assert m is not None and m['error']<.46
    s=sim(m)
    a,e,h,sep,gap=structure(s)
    s.integrator='whfast';s.ri_whfast.safe_mode=0
    s.ri_whfast.keep_unsynchronized=1
    s.dt=m['planets'][0].period/nstep
    # Stop on a close approach and report, without extrapolating WHFast through an encounter.
    s.exit_min_distance=np.min(h)
    s.exit_max_distance=1.
    s.t=0.
    if chaos:s.init_megno(seed=seed)
    E0=s.energy()
    mxerr=0.;mxe=e.max();maxda=0.;gmin=gap.min();prev=0.;mh=np.nan
    ok='complete'
    rows=[]
    with warnings.catch_warnings(record=True) as caught:
        grid=np.linspace(0.,years*365.25,101)[1:]
        for it,t in enumerate(grid):
            try:s.integrate(t,exact_finish_time=0)
            except rebound.Encounter:ok='encounter';break
            except rebound.Escape:ok='escape';break
            s.synchronize()
            y=s.megno() if chaos else np.nan
            if it==49:mh=y
            a1,e1,h1,sp1,gap1=structure(s)
            err=abs(s.energy()/E0-1.)
            da=np.max(abs(a1/a-1.))
            mxerr=max(mxerr,err);maxda=max(da,maxda)
            mxe=max(mxe,e1.max());gmin=min(gmin,gap1.min())
            prev=s.t
            if keep:
                item=dict(time_yr=prev/365.25,Y=y,dE=err)
                for k,aa,ee in zip(m['keys'],a1,e1):item.update({k+'_a':aa,k+'_e':ee})
                rows.append(item)
            if not np.isfinite(err+da):ok='nonfinite';break
            if da>.1:ok='axis_change';break
            if err>.001:ok='energy';break
    out=dict(tag=tag,seed=seed,trial=j,nstep=nstep,dt=s.dt,years=years,completed=s.t/365.25,events=ok,
        aDrift=maxda,e_max=mxe,e0_max=e.max(),deltaE=mxerr,sep0=sep.min(),gap0=gap.min(),gap_min=gmin,
        Yhalf=mh,Y=s.megno() if chaos else np.nan,time=time.monotonic()-tic,warnings=[str(q.message) for q in caught][:2])
    if keep:pd.DataFrame(rows).to_csv(path.with_suffix('.csv'),index=False)
    path.with_suffix('.tmp').write_text(json.dumps(out,default=lambda x:x.item()))
    path.with_suffix('.tmp').replace(path)
    return out
def summary():
    z=pd.DataFrame([json.loads(f.read_text()) for f in sorted(DYN.glob('*.json'))])
    z['regular']=z.Y.between(1.5,2.5)
    z['full']=z.events=='complete'
    z['nonoverlap']=z.gap_min>0
    z.to_csv(DEST/'stability.csv',index=False)
    t=z.groupby(['tag','years','nstep'],dropna=False).agg(count=('seed','size'),ndist=('trial','nunique'),full=('full','sum'),regular=('regular','sum'),nonoverlap=('nonoverlap','sum'),Ymed=('Y','median'),Ymax=('Y','max'),minHill=('sep0','min'),maxE=('e_max','max'),maxDrift=('aDrift','max'),maxErr=('deltaE','max')).reset_index()
    t.to_csv(DEST/'stable_summary.csv',index=False)
    print(t.to_string(index=False),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        tag,n,seed,yr,N=arg.split(':')
        for i in range(int(n)):
            res=run_one(tag,i,int(seed)+i,float(yr),float(N),keep=tag.startswith('nominal'))
            if i<2 or (i+1)%10==0:print('run',tag,i+1,str(res['events']),res['Y'],res['deltaE'],res['time'],res['warnings'],flush=True)
    summary()

