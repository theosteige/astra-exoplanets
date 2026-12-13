"""Paired forward integrations to examine mass information from the timing of b and c.
No HIP 8152 RV amplitudes for the new candidate used in generating the mass grid.
"""
from hip_dynamics import *
from scipy.stats import qmc
from scipy.special import ndtri
from functools import lru_cache
from pathlib import Path
from numpy.linalg import norm
TRIAL=DEST/'time_pairs'
TRIAL.mkdir(exist_ok=True)
def inputs(power,seed,width,inner):
    keys=ORDER if inner else ORDER[1:]
    k=len(keys)
    a=qmc.Sobol(3*k+2,scramble=True,seed=seed).random_base2(power)
    v=ndtri(np.clip(a,1.e-10,1.-1.e-10))
    m=np.array([NOMASS[x] for x in keys])+v[:,:k]*[MERR[x] for x in keys]
    m[:,:-1]=np.clip(m[:,:-1],.15,18.)
    m[:,-1]=a[:,k-1]*30.
    ev=v[:,k:-2].reshape(len(a),k,2)*width
    ms=.838+.042*v[:,-2];rs=.958+.039*v[:,-1]
    e=norm(ev,axis=2)
    ab=np.array([(BASE[x][1]/365.25)**(2./3.) for x in keys])
    keep=(e.max(1)<.26)&((ab[1:]*(1.-e[:,1:])-ab[:-1]*(1.+e[:,:-1])).min(1)>0.)
    return keys,m,ev,ms,rs,keep
def calc(keys,m,e,ms,rs,i,width,dt=.23,check=False,solver=predict):
    row=dict(trial=i,inner=len(keys)==4,width=width,Ms=ms,Rs=rs)
    for j,k in enumerate(keys):
        row.update({k+'_M':m[j],k+'_h':e[j,0],k+'_k':e[j,1]})
    for label in ['massless','massive']:
        mass=m.copy()
        if label=='massless':mass[-1]=1.e-6
        s=solver(keys,mass,e,ms,rs,dt=dt,end=END if label=='massive' else PHOT_END,nit=6)
        if s is None or s['error']>.3:return
        row[label+'_error']=s['error']
        for k in ['b','c','long']:
            pred=s['out'][k]['dtobs']
            for n,u in zip(project(k)[1],pred):
                row[label+'_'+k+'_'+str(n)]=u
            row[label+'_'+k+'_rms']=np.sqrt(np.mean(pred**2))
        if label=='massless' and check:
            q=predict(keys[:-1],mass[:-1],e[:-1],ms,rs,dt=dt,end=PHOT_END,nit=6)
            assert q is not None
            row['massless_error_check']=max(abs(q['out'][k]['dtobs']-s['out'][k]['dtobs']).max() for k in ['b','c'])
        if label=='massive':
            t=s['out']['long']
            for n in [-71]+list(range(2,31)):
                v=t['dt'][t['cycle']==n]
                if len(v):row['pred_'+str(n)]=v[0]
    return row
def run(label,power,seed,width,inner,start=0,end=None):
    dest=TRIAL/label;dest.mkdir(exist_ok=True)
    t=time.monotonic()
    keys,m,ev,ms,rs,keep=inputs(power,seed,width,inner)
    if end is None:end=len(m)
    meta=dict(label=label,power=power,seed=seed,width=width,inner=inner,proposed=len(m),kept=int(keep.sum()))
    J=dest/'meta.json'
    if J.exists():assert json.loads(J.read_text())==meta
    else:J.write_text(json.dumps(meta,indent=2))
    print('start',meta,'range',start,end,flush=True)
    for j in range(start,end,128):
        a=dest/f'{j:06d}.parquet'
        if a.is_file():continue
        rows=[]
        for i in range(j,min(end,j+128)):
            if not keep[i]:continue
            r=calc(keys,m[i],ev[i],ms[i],rs[i],i,width)
            if r:rows.append(r)
        tmp=a.with_suffix('.tmp')
        pd.DataFrame(rows).to_parquet(tmp,index=False)
        tmp.replace(a)
        print(label,'end',j+128,'retained',len(rows),'elapsed',round(time.monotonic()-t,1),flush=True)
def checks():
    rows=[];t=time.monotonic()
    for inner in [False,True]:
        keys,m,ev,ms,rs,keep=inputs(7,119301,.07,inner)
        for j in np.flatnonzero(keep)[:10]:
            s=calc(keys,m[j],ev[j],ms[j],rs[j],j,.07,check=True)
            ref=calc(keys,m[j],ev[j],ms[j],rs[j],j,.07,dt=.115)
            if not s or not ref:continue
            row=dict(trial=j,inner=inner,zero=s['massless_error_check'])
            for k in ['b','c','long']:
                row[k]=max(abs(s[u]-ref[u])for u in s if u.startswith('massive_'+k+'_'))
            rows.append(row)
    a=pd.DataFrame(rows)
    a.to_csv(TRIAL/'numerical.csv',index=False)
    print('checks min',len(a),a.max().to_dict(),'seconds',time.monotonic()-t,flush=True)
    assert max(a.zero)<.02 and max(a[['b','c','long']].max())<.25
def load(label):
    return pd.concat([pd.read_parquet(f) for f in sorted((TRIAL/label).glob('*.parquet'))],ignore_index=True)
if __name__=='__main__':
    for a in sys.argv[1:]:
        if a=='check':checks();continue
        name,power,seed,width,inner=a.split(':')
        run(name,int(power),int(seed),float(width),bool(int(inner)))

