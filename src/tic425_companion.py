"""Check the wide co-moving K star and all available bright field sources at the predicted times."""
from tic425_phot import *
from sparse_follow import qlp
import glob
from pathlib import Path
from functools import lru_cache
import traceback,math
NEAR=425561258
SALL=[13]+SECS
DEF=HOME/'companions'; DEF.mkdir(exist_ok=True)
def pairs():
    f=next(Path('results/bright/validation/425561347').glob('*main_clean_1_1500000_9_stars.csv'))
    df=pd.read_csv(f)
    return df[(df.tdepth>0)&(df.ID!=T)].sort_values('Tmag')
def read(t,s):
    a=qlp(t,s)
    print('read',t,s,len(a['TIME']),list(a)[:10],flush=True)
    return a
def get():
    print(pairs()[['ID','Tmag','tdepth','sep (arcsec)']].to_string(index=False))
    jobs=[(t,s)for t in [NEAR,T]for s in SALL]
    jobs+=[(int(t),s) for t in pairs().query("Tmag<13.51").ID if t!=NEAR for s in SALL]
    print(parallel(lambda x:read(*x),jobs,2),flush=True)
def data(t,s,source,a):
    x=a['TIME'].astype(float);dt=np.nanmedian(np.diff(x))
    if source not in a:return
    y=a[source].astype(float);q=a['QUALITY']
    ok=np.isfinite(x+y)&(y>0.)
    u=SimpleNamespace(t=x,y=y,e=np.ones_like(x),qual=q,ok=ok&(q==0),valid=ok,dt=dt,fac=1.,s=s,a=a,mode=source,lo=np.nanmin(x),hi=np.nanmax(x))
    return u
def report():
    rows=[]
    for t in [T]+pairs().ID.astype(int).tolist():
        for s in SALL:
            if not Path(f'data/sparse/{t}/qlp-s{s:04d}.fits').exists():continue
            q=qlp(t,s)
            for col in ['SAP_FLUX','KSPSAP_FLUX','DET_FLUX','KSPSAP_FLUX_SML','KSPSAP_FLUX_LAG','SAP_FLUX_SML','SAP_FLUX_LAG']:
                v=data(t,s,col,q)
                if not v:continue
                m=body(0)
                for k,cy,tc in events(s):
                    if k!=0:continue
                    w=vis(v,T,tc,m.days,cy,fac=0,degree=1,width=3.,binwin=1)
                    if not w:continue
                    g=template(m,w.x,w.dt)
                    if np.sum(g)<1:continue
                    if t==T:
                        for p in models()[1:]:w.y+=p.depth*template(p,delta(w.t,p.period,p.epoch),w.dt)
                    p=fixed(w.x,w.y,w.X,w.err,g,ref=m.depth)
                    rows.append(dict(t=t,s=s,cy=cy,col=col,n=len(w.t),dt=w.dt,nin=w.inside,**p))
    z=pd.DataFrame(rows);z.to_csv(DEF/'visits.csv',index=False)
    rows=[]
    for (t,col),u in z.groupby(['t','col']):
        w=(.5*(u.lo+u.hi))**-2
        dep=(u.depth@w)/w.sum();err=1./w.sum()**.5
        a=body(0).depth if t==T else 1.e6*pairs().set_index('ID').loc[t,'tdepth']
        rows.append(dict(t=t,col=col,n=len(u),depth=dep,err=err,z=dep/err,maxloss=u.depth.max(),pred_if_TIC=a,deficit=(a-dep)/err))
    a=pd.DataFrame(rows);a.to_csv(DEF/'summary.csv',index=False)
    print(a.round(2).to_string(index=False),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:globals()[arg]()
