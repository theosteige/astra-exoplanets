"""One set of orbital parameters for TTVs and RVs, local to the transit clock.
A diagnostic conditioned on the light-curve interpretation. Every b,c mass is
importance-corrected. No second use of RV-based measurements as mass priors.
"""
from hip_continuation import *
from hip_ttv_score import Score
from hip_rv import data as velocities
from scipy.special import ndtr,ndtri
from scipy.stats import qmc
from pathlib import Path
import sys
BANK=DEST/'coupled'
BANK.mkdir(exist_ok=True)
@lru_cache(None)
def times():
    d=velocities()
    t=d.t.values.astype(float)
    assert len(t)==120 and np.all(np.diff(t)>0.) and min(t)>START and max(t)<PHOT_END
    return t.tolist()
def propose(u,key,core=.88):
    lo,hi=.1,22.
    m,s={'b':(7.2,2.3),'c':(8.8,2.8)}[key]
    a=ndtr((lo-m)/s);b=ndtr((hi-m)/s)
    v=np.clip(u/core,0.,1.)
    x=m+s*ndtri(a+v*(b-a))
    y=np.where(u<core,x,lo+(hi-lo)*(u-core)/(1.-core))
    assert np.all((y>=lo)&(y<=hi))
    q=(1.-core)/(hi-lo)+core/((b-a)*s*np.sqrt(2.*np.pi))*np.exp(-.5*((y-m)/s)**2)
    return y,-np.log((hi-lo)*q)
def candidates(seed,power,width,inner):
    keys=ORDER if inner else ORDER[1:]
    k=len(keys)
    u=qmc.Sobol(3*k+2,scramble=True,seed=seed).random_base2(power)
    masses=np.empty((len(u),k))
    v=ndtri(np.clip(u,1.e-10,1.-1.e-10))
    lp=np.zeros(len(u))
    for i,key in enumerate(keys):
        if key in ('b','c'):
            masses[:,i],wt=propose(u[:,i],key)
            lp+=wt
        else:masses[:,i]=u[:,i]*(30. if key=='long' else 9.)
    ecc=v[:,k:-2].reshape(-1,k,2)*width
    ms=.838+.042*v[:,-2];rs=.958+.039*v[:,-1]
    a=np.array([(BASE[key][1]/365.25)**(2./3.)for key in keys])
    e=norm(ecc,axis=2)
    good=(e.max(axis=1)<.26)&(np.min(a[1:]*(1.-e[:,1:])-a[:-1]*(1.+e[:,:-1]),axis=1)>0.)
    return keys,masses,ecc,ms,rs,lp,good
def pair(keys,m,ev,ms,rs,i,seed,lp=0.,dt=.19,verify_ias=False):
    row=dict(seed=seed,trial=i,Ms=ms,Rs=rs,ln_corr=lp)
    for j,k in enumerate(keys):
        row.update({k+'_M':m[j],k+'_h':ev[j,0],k+'_k':ev[j,1]})
    vr=[];verif=[]
    for label in ['massless','massive']:
        mass=m.copy()
        if label=='massless':mass[-1]=1.e-6
        s=continuation(keys,mass,ev,ms,rs,dt=dt,end=4420.)
        if not s or s['error']>.3:return None
        _,rv=integrate(s['planets'],ms,dt=dt,end=4420.,rv=times())
        assert len(rv)==120 and np.isfinite(rv).all() and max(abs(rv))<200
        vr.append(rv)
        s['rv']=rv
        row[label+'_error']=s['error']
        for k in ['b','c','long']:
            pred=s['out'][k]['dtobs']
            for n,u in zip(project(k)[1],pred):
                row[label+'_'+k+'_'+str(n)]=u
        if label=='massive':
            a=s['out']['long']
            row['future_3']=a['dt'][a['cycle']==3][0]
        if verify_ias:
            v=verify(s,times())
            verif.append(v.assign(trial=i,seed=seed,branch=label))
    return row,np.stack(vr),verif
@lru_cache(None)
def scores():
    return {k:Score(k,span=60.,step=2.,wide=True)for k in ['b','c','long']}
def check():
    tables=[]
    for inner,seed,wd in [(False,550223,.035),(True,550224,.035),(False,550225,.07)]:
        keys,m,e,ms,rs,lp,valid=candidates(seed,6,wd,inner)
        for i in np.flatnonzero(valid)[:4]:
            item=pair(keys,m[i],e[i],ms[i],rs[i],i,seed,lp[i],verify_ias=True)
            if item is None:continue
            r,v,c=item
            a=pd.concat(c,ignore_index=True)
            a['inner']=inner
            a['width']=wd
            tables.append(a)
            print('verify',inner,seed,i,'dv',a.delta_ms.abs().max(),'dt',a.delta_sec.abs().max(),flush=True)
    allv=pd.concat(tables,ignore_index=True)
    allv.to_csv(BANK/'ias15.csv',index=False)
    assert allv.delta_ms.abs().max()<.02 and allv.delta_sec.abs().max()<70.
    for k,v in scores().items():
        print(k,v.ne,v.nt,v.ns,v.base)
def run(name,seed,power=10,width=.035,inner=False,dt=.19):
    folder=BANK/name;folder.mkdir(exist_ok=True)
    before=time.monotonic()
    keys,m,e,ms,rs,lp,valid=candidates(seed,power,width,inner)
    meta=dict(seed=seed,power=power,width=width,inner=inner,keys=list(keys),dt=dt,good=int(valid.sum()),n=len(valid))
    mf=folder/f'{seed}.json'
    if not mf.exists():mf.write_text(json.dumps(meta,indent=2))
    else:assert json.loads(mf.read_text())==meta
    score=scores()
    for i in range(0,len(valid),128):
        stem=folder/f'{seed}_{i:05d}'
        if stem.with_suffix('.parquet').exists():continue
        rows=[];vs=[];fails=[]
        for j in range(i,min(i+128,len(m))):
            if not valid[j]:continue
            ret=pair(keys,m[j],e[j],ms[j],rs[j],j,seed,lp[j],dt)
            if ret is None:
                fails.append(j)
                continue
            a,v,c=ret;rows.append(a);vs.append(v)
        d=pd.DataFrame(rows)
        for k,sc in score.items():
            for branch in ('massless','massive'):
                d['lt_'+k+'_'+branch]=sc.scores(d,branch)
        tmp=stem.with_suffix('.tmp')
        with tmp.open('wb')as h:
            np.savez(h,t=np.array(times()),v=np.array(vs,dtype=np.float32),trial=d.trial.values,fail=np.array(fails,int))
        tmp.replace(stem.with_suffix('.npz'))
        d.to_parquet(tmp,index=False);tmp.replace(stem.with_suffix('.parquet'))
        print(name,seed,i+128,len(d),'elapsed',round(time.monotonic()-before,2),'lost',fails,flush=True)
def fetch(name,partial=False):
    folder=BANK/name
    frames=[];rvs=[]
    for f in sorted(folder.glob('*.json')):
        meta=json.loads(f.read_text())
        ids=0
        for s in sorted(folder.glob(f.stem+'_*.parquet')):
            d=pd.read_parquet(s)
            with np.load(s.with_suffix('.npz'))as r:
                assert np.array_equal(d.trial,r['trial']) and np.all(np.array(times())==r['t'])
                ids+=len(d)+len(r['fail'])
                rvs.append(r['v'].astype(float))
            frames.append(d)
        if not partial:assert ids==meta['good'],(f,ids,meta['good'])
    a=pd.concat(frames,ignore_index=True);v=np.concatenate(rvs)
    assert not a[['seed','trial']].duplicated().sum() and len(a)==len(v)
    return a,v
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='check':check()
        else:
            label,seed,n,power,width,inner,dt=arg.split(':')
            for j in range(int(n)):run(label,int(seed)+j,int(power),float(width),bool(int(inner)),float(dt))
