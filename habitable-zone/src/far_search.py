"""Symmetric period search on the registered discovery prefix only."""
from types import SimpleNamespace
from pathlib import Path
import warnings,sys,os,time,hashlib,json,gzip
import numpy as np
import pandas as pd
import far_data as fd
import mixed_search as ms
import recovery
LOCK='0d160abcf1e94ea408a673ea69582ce3908cf3a9b7a4bf9f7968869f5b473940'
SCAN=fd.W.parent/'scan'
RPT=fd.D/'explore'
def verify():
    return fd.authorize(LOCK)
def adapt(star):
    x=SimpleNamespace(**star._asdict())
    x.hzmin=.98*x.prv
    x.hzmax=min(188.,1.02*x.pem)
    return x
def sources(tic):
    a=verify()[1][tic]
    assert len(a)>=5
    return [fd.key(tic,s) for s in sorted(a)]
def data_for(tic):
    y=list(fd.records(LOCK,tic))
    assert all(int(m['SECTOR']) in verify()[1][tic] for m,*_ in y)
    return y
def epochs(visits,p,t0,d):
    # Demand >48% of nominal duration under quality and window exclusions.
    out=[]
    for m,t,x,y,exp in visits:
        if not len(t):continue
        for j in range(int(np.ceil((t.min()-t0)/p)),int(np.floor((t.max()-t0)/p))+1):
            tc=t0+p*j
            it=np.abs(t-tc)<.45*d
            if np.sum(exp[it])/86400>.48*d:out.append((tc,int(m['SECTOR'])))
    return out
def simulate(r,y):
    rng=np.random.default_rng(int(r.tic)+4177)
    rows=[]
    if len(y)<2:return rows
    for R in [1.5,2.25]:
        p=np.exp(rng.uniform(np.log(r.prv),np.log(min(r.pem,150.))))
        t0=1620.+rng.uniform(0,p)
        d=r.td/24.*(p/r.prg)**(1/3)*np.sqrt(1.-rng.uniform(.0,.82)**2)
        amp=(R/(109.076*r.rad))**2*1e6
        e=epochs(y,p,t0,d)
        for sg in (1,-1):
            a=ms.discover(r,y,nmax=12,nsmax=70,inject=(p,t0,d,sg*amp))
            v=recovery.evaluate(a,p,t0,d,sg,e)
            rows.append(dict(tic=int(r.tic),radius=R,P=p,T=t0,D=d,depth=sg*amp,nv=len(y),**v))
    return rows
def survey(tic):
    r=adapt(verify()[0][tic]);y=data_for(tic)
    a=ms.discover(r,y,nmax=12,nsmax=70)
    out=a if len(a) else pd.DataFrame(columns=['tic','sign','kind','rank']+ms.KE+['rp','dr','flux'])
    out['nvisit']=len(y)
    out['sources']=hashlib.sha256('\n'.join(m['sha256'] for m,*_ in y).encode()).hexdigest()
    return out
def save(df,path):
    path.parent.mkdir(exist_ok=True,parents=True)
    buf=df.to_csv(index=False,float_format='%.12g').encode()
    if path.suffix=='.gz':buf=gzip.compress(buf,mtime=0)
    fd.put(path,buf)
def run(op='scan'):
    stars,allow=verify();ms.kernel()
    i=0
    for r in sorted(stars.values(),key=lambda row:row.order):
        tic=int(r.tic)
        if op=='inject' and r.order%4!=1:continue
        f=SCAN/op/f'{tic}.csv.gz'
        if f.exists() or not all(p.is_file() for p in sources(tic)):continue
        k=time.monotonic()
        a=survey(tic) if op=='scan' else pd.DataFrame(simulate(adapt(r),data_for(tic)))
        save(a,f)
        i+=1
        if i<=4 or i%8==0:print(i,r.order,tic,len(a),round(time.monotonic()-k,2),flush=True)
    print('completed',op,i)
def controls():
    a=ms.stars()
    out=[]
    for r in a[a.group=='control'].itertuples():
        m=ms.CONTROL_MASK.get(r.tic,[])
        y=ms.records(r)
        name,p,t,dh=recovery.ACTUAL[r.tic]
        q=ms.discover(r,y,nmax=12,nsmax=70,mask=m)
        v=recovery.evaluate(q,p,t,dh/24.,1,epochs(y,p,t,dh/24.))
        out.append(dict(name=name,tic=int(r.tic),mask=len(m),**v))
        print(name,v['rank'],v['nobs'],v['period_ratio'],flush=True)
    assert len(out)==7
    save(pd.DataFrame(out),RPT/'controls.csv')
def collect(op='scan',draft=False):
    t=[]
    for r in sorted(verify()[0].values(),key=lambda row:row.order):
        if op=='inject' and r.order%4!=1:continue
        f=SCAN/op/f'{r.tic}.csv.gz'
        if not f.exists() and draft:continue
        try:
            z=pd.read_csv(f)
        except pd.errors.EmptyDataError:continue
        if len(z):
            assert (z.tic==r.tic).all()
            t.append(z)
    return pd.concat(t,ignore_index=True)
if __name__=='__main__':
    assert __debug__
    op=sys.argv[1]
    if op in ('scan','inject'):run(op)
    elif op=='controls':controls()
    elif op=='summary':
        for key in ('scan','inject'):
            z=collect(key);print(key,len(z),z.tic.nunique())
            save(z,RPT/(key+'.csv.gz'))
    else:raise ValueError(op)
