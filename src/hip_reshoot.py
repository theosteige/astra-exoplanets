"""Repair rejected timing samples with a multivariate shooting method.
The original trial bank stays unchanged. Do not select trials by timing fit or mass.
"""
from hip_ttv_trials import *
from scipy.optimize import root
def shoot(keys,masses,ev,ms=.838,rs=.958,dt=.23,end=END,nit=6,rv=None,initial=None,bmax=17,maxfev=48):
    # Time offset and period offset scaled to roughly the same units at
    # the endpoints of the data. The residual Jacobian is close to I for
    # modest eccentricities. Update empirically for the more difficult cases.
    scale=np.array([[1.,2935./BASE[k][1]]for k in keys])
    npar=scale.size
    eps0=np.zeros(npar,float) if initial is None else (initial*scale).ravel()
    best=[np.inf,None]
    n=0
    def func(z):
        nonlocal n
        n+=1
        eps=z.reshape(scale.shape)/scale
        if not np.isfinite(eps).all() or np.max(abs(z))>70.:return z+np.sign(z)*.5
        ps=params(keys,masses,ev,eps,ms,rs)
        tr,vr=integrate(ps,ms,dt,end,rv)
        errors=[];error=0.;out={}
        for i,k in enumerate(keys):
            n0,need,X,U=project(k)
            t=tr[2,tr[0]==i]
            e0,p0=BASE[k][:2]
            step=np.rint((t-e0)/p0).astype(int)
            if not len(step) or not (np.diff(step)==1).all() or need.min()<step.min() or need.max()>step.max():return z+np.sign(z)*.5+.01
            ids=need-step[0]
            r=t-(e0+step*p0)
            u=U@r[ids]
            errors.append(u)
            error=max(error,np.max(abs(X@u))*1440.)
            v=r-u[0]-u[1]*(step-n0)
            out[k]=dict(cycle=step,dt=v*1440.,dtobs=v[ids]*1440.,tnum=t)
        if error<best[0]:
            best[:]=[error,dict(keys=keys,planets=ps,out=out,rv=vr,shift=eps.copy(),error=error,nit=n,Ms=ms,Rs=rs)]
        return (np.array(errors)*scale).ravel()
    def report():
        if best[1]:best[1]['ncall']=n
        return best[1]
    z=eps0.copy();B=np.eye(npar);f=func(z)
    for j in range(bmax):
        if best[0]<.008:return report()
        dz=-B@f
        if np.max(abs(dz))>4.5:dz*=4.5/np.max(abs(dz))
        h=z+dz
        r=func(h)
        y=r-f
        den=dz@B@y
        if abs(den)>1.e-15*max(1.,np.linalg.norm(dz)*np.linalg.norm(y)):
            B+=np.outer(dz-B@y,dz@B)/den
        else:B=np.eye(npar)
        if j>4 and norm(r)>8.*norm(f):
            B=np.eye(npar)
            if best[1] is not None:
                h=(best[1]['shift']*scale).ravel()
                r=func(h)
        z=h;f=r
    if best[1] is not None and best[0]>.04:
        z=(best[1]['shift']*scale).ravel()
        root(func,z,method='hybr',options={'eps':1.e-12,'xtol':1.e-5,'maxfev':maxfev,'factor':.5})
    return report()
def run(label,lower=0,stop=None):
    start=time.monotonic();bank=TRIAL/label
    m=json.loads((bank/'meta.json').read_text())
    keys,masses,e,ms,rs,keep=inputs(m['power'],m['seed'],m['width'],m['inner'])
    dest=TRIAL/(label+'_root');dest.mkdir(exist_ok=True)
    meta=dict(m,label=label+'_root',original=label,method='Broyden+hybr rescue')
    assert len(list(bank.glob('*.parquet')))*128==m['proposed']
    (dest/'meta.json').write_text(json.dumps(meta,indent=2))
    stop=m['proposed'] if stop is None else stop
    n0=nrec=nfail=0
    for j in range(lower,stop,128):
        file=dest/f'{j:06d}.parquet'
        if file.is_file():continue
        d=pd.read_parquet(bank/file.name)
        d['rescued']=False;n0+=len(d)
        miss=np.setdiff1d(np.flatnonzero(keep[j:j+128])+j,d.trial.to_numpy())
        rows=[];failed=[]
        for i in miss:
            v=calc(keys,masses[i],e[i],ms[i],rs[i],i,m['width'],solver=shoot)
            if v:
                v['rescued']=True;rows.append(v);nrec+=1
            else:
                failed.append(int(i));nfail+=1
        if rows:d=pd.concat([d,pd.DataFrame(rows)],ignore_index=True).sort_values('trial')
        tmp=file.with_suffix('.tmp')
        d.to_parquet(tmp,index=False)
        assert d.trial.is_unique and len(d)+len(failed)==keep[j:j+128].sum()
        tmp.replace(file)
        if j%512==0 or failed or j+128>=stop:
            print(label,j+128,'old',n0,'rescued',nrec,'failed',nfail,'elapsed',round(time.monotonic()-start,1),'failed here',failed,flush=True)
def checks():
    d=load('modest').head(10)
    meta=json.loads((TRIAL/'modest'/'meta.json').read_text())
    keys,ma,e,ms,rs,keep=inputs(meta['power'],meta['seed'],meta['width'],meta['inner'])
    o=[]
    for i in d.trial:
        state=calc(keys,ma[i],e[i],ms[i],rs[i],i,meta['width'],solver=shoot)
        diffs={k:abs(d.loc[d.trial==i,k].iloc[0]-v) for k,v in state.items() if k.startswith(('pred_','massive_','massless_')) and not k.endswith('error')}
        o.append(max(diffs.values()))
    print('max difference vs default',round(max(o),6),'min',flush=True)
    assert max(o)<.05
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='check':checks();continue
        lab,*i=arg.split(':')
        run(lab,*map(int,i))
