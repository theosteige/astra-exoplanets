"""Continue converged orbital elements in eccentricity, then try mass if necessary.
Used for hard high-eccentricity trials only. No weighting by timing evidence.
"""
from hip_reshoot import *
def continuation(keys,masses,ev,ms=.838,rs=.958,dt=.23,end=END,nit=6,rv=None):
    trial=shoot(keys,masses,ev,ms,rs,dt=dt,end=end,rv=rv)
    if trial and trial['error']<.3:return trial
    for path in ['ecc','mass']:
        f=0.
        step=.50 if path=='ecc' else .28
        prev=None;last=None;prevf=0.
        for n in range(17):
            t=min(f+step,1.)
            if t>=.99999:t=1.
            mass=masses if path=='ecc' else masses*t
            el=ev*t if path=='ecc' else ev
            start=None
            if last is not None:
                start=last
                if prev is not None:start=start+(last-prev)*((t-f)/(f-prevf))
                elif path=='mass':start=last*(t/f)
            v=shoot(keys,mass,el,ms,rs,dt=dt,end=end if t==1 else PHOT_END,rv=rv,initial=start,
                    bmax=7,maxfev=68 if t==1 else 32)
            if v and v['error']<.3:
                if t==1.:return v
                prevf,prev=f,last
                f,last=t,v['shift']
                step=min(step*1.35,1.-f)
            else:
                step*=.45
                if step<.006:break
    return trial
def run(label):
    start=time.monotonic();bank=TRIAL/label
    m=json.loads((bank/'meta.json').read_text())
    keys,masses,e,ms,rs,keep=inputs(m['power'],m['seed'],m['width'],m['inner'])
    dest=TRIAL/(label+'_cont');dest.mkdir(exist_ok=True)
    meta=dict(m,label=dest.name,original=label,method='continuation in e or mass')
    assert len(list(bank.glob('*.parquet')))*128==m['proposed']
    (dest/'meta.json').write_text(json.dumps(meta,indent=2))
    n0=nrec=nfail=0
    for j in range(0,m['proposed'],128):
        file=dest/f'{j:06d}.parquet'
        if file.is_file():continue
        d=pd.read_parquet(bank/file.name)
        d['continued']=False;n0+=len(d)
        miss=np.setdiff1d(np.flatnonzero(keep[j:j+128])+j,d.trial.to_numpy())
        rows=[];failed=[]
        for i in miss:
            v=calc(keys,masses[i],e[i],ms[i],rs[i],i,m['width'],solver=continuation)
            if v:
                v['rescued']=v['continued']=True;rows.append(v);nrec+=1
            else:
                failed.append(int(i));nfail+=1
        if rows:d=pd.concat([d,pd.DataFrame(rows)],ignore_index=True).sort_values('trial')
        tmp=file.with_suffix('.tmp')
        d.to_parquet(tmp,index=False)
        assert d.trial.is_unique and len(d)+len(failed)==keep[j:j+128].sum()
        tmp.replace(file)
        print(label,j+128,'old',n0,'continued',nrec,'failed',nfail,'elapsed',round(time.monotonic()-start,1),'failed here',failed,flush=True)
if __name__=='__main__':run('high_root')
