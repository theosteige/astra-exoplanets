"""Prospective fixed transit tests for HIP 37171 in S110 and S111."""
from hip37171_extra import *
from focus_pixels import sub,retrieve,header
from astropy.time import Time
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy import units as u,constants as ct
from astropy.utils import iers
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace as NS
from traceback import print_exc
iers.conf.auto_download=False
F=HOME/'ffi';F.mkdir(exist_ok=True)
CY={7:[0,1],34:[41],61:[81],88:[121],108:[153],109:[155],110:[156,157],111:[158]}
def seal():
    fn=F/'lock.json'
    if not fn.exists():
        files=list(sorted(HOME.glob('j0_main_*.parquet')));assert len(files)==3
        assert not any(sub(T,s,'ffi').exists()for s in [110,111])
        files+=[HOME/'precheck.json',Path(__file__),Path('src/hip37171_fit.py'),Path('src/hip37171_extra.py'),Path('src/focus_pixels.py'),
                Path('src/multi_series.py'),Path('src/hip_auxlikelihood.py'),Path('reports/37171_ffi_plan.md'),R/'extra_sectors/Z_lock.csv']
        a=samples()
        v=dict(timestamp=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),files={str(p):sha(p.read_bytes())for p in files},times={str(n):values(a.epoch+n*a.period)for n in [156,157,158]},params={k:values(a[k])for k in ['epoch','period','depth','hours','k','b']})
        save(fn,json.dumps(v,indent=1).encode())
    v=json.loads(fn.read_bytes())
    for p,h in v['files'].items():assert sha(Path(p).read_bytes())==h
    return v
def fetch(sec):
    seal()
    f=retrieve(T,sec,[],k='ffi',size=15)
    h=json.loads(f.with_suffix('.json').read_bytes())
    print('fetched',sec,h['start'],h['stop'],h['n'],h['xc'],h['yc'],flush=True)
@lru_cache(3)
def base(s):
    f=sub(T,s,'ffi');h=json.loads(f.with_suffix('.json').read_bytes())
    assert sha(f.read_bytes())==h['sha_npz']
    with np.load(f)as p:
        y=p['FLUX'].astype(float);e=p['FLUX_ERR'].astype(float)
        org=p['TIME'].astype(float);bc=p['TIMECORR'].astype(float)
        xg,yg=float(p['x']),float(p['y'])
        rows,cols=np.indices(y.shape[1:])
        r=np.hypot(cols-xg,rows-yg)
        q=p['QUALITY'].astype(int);dt=float(p['exp'])
    t=org.copy()
    # Substitute Earth at geocenter for spacecraft. The maximum omission
    # in the TESS orbit is ~1.3 s. Also report unmodified time.
    m=np.isfinite(org+bc)
    tt=Time(2457000.+org[m]-bc[m],format='jd',scale='tdb')
    p=get_body_barycentric('earth',tt).xyz.to_value(u.au)
    n=SkyCoord(h['ra'],h['dec'],unit='deg').cartesian.xyz.value
    t[m]=org[m]-bc[m]+(n@p)*(ct.au/ct.c).to_value(u.day)
    print('sector',s,'quality',sum(q==0),'dt',dt,'delta_s',np.round(np.nanpercentile((t-org)*86400,[5,50,95]),3),
          'rad',r.min(),'shape',y.shape,flush=True)
    return NS(r=r,q=q,t=t,org=org,dt=dt,f=y,e=e,sky=np.nanmedian(y[:,r>5.],axis=1))
def curve(s,radius=2.5,sky=True,clock='target',allow=False):
    z=base(s);ap=z.r<=radius;n=ap.sum()
    t=z.t if clock=='target'else z.org
    y=z.f[:,ap].sum(axis=1)-(z.sky*n if sky else 0.)
    e=np.sqrt((z.e[:,ap]**2).sum(axis=1))
    valid=np.isfinite(y+e+t)&(e>0)
    ok=valid&((z.q&~32768)==0 if allow else z.q==0)
    return NS(s=s,t=t,dt=z.dt,y=y,e=e,fac=1.,qual=z.q,valid=valid,ok=ok,mode='ffi')
def lnp(w,draw):
    g=np.column_stack([template(u,w.t-u.epoch-u.period*w.cy,w.dt)*u.depth for u in draw.itertuples()])
    y=np.column_stack([w.y,w.y[:,None]+g])
    L=[]
    for amp,rho in grid():
        c,F0=projector(w.x,w.X,w.err,amp,rho)
        L.append(c-.5*np.sum(F0(y)**2,axis=0))
    v=logsumexp(L,axis=0)
    return v[1:]-v[0]
def test(s,n=2048,seed=905381):
    seal();m=body(0);u=samples();rng=np.random.default_rng(seed)
    a=u.iloc[rng.integers(len(u),size=n)]
    rec=[];picks=[]
    for tag,ap,sky,deg,clock in [('primary',2.5,True,1,'target'),('r2',2.,True,1,'target'),('r35',3.5,True,1,'target'),
                      ('plain',2.5,False,1,'target'),('quad',2.5,True,2,'target'),('ccd',2.5,True,1,'ccd')]:
        v=curve(s,ap,sky,clock)
        L=[];Y=[]
        for cy in CY[s]:
            mid=m.epoch+cy*m.period
            w=vis(v,T,mid,m.days,cy,fac=0.,degree=deg,binwin=1,width=3.)
            if not w:
                print('no data',s,tag,cy,sum(abs(v.t-mid)<m.days*.5),sum(v.ok&(abs(v.t-mid)<m.days*.5)),flush=True)
                continue
            w.g=template(m,w.x,w.dt)
            z=fixed(w.x,w.y,w.X,w.err,w.g,ref=m.depth)
            L.append(getcurve(w))
            r=dict(s=s,cy=cy,tag=tag,mid=mid,n=w.n,nin=w.inside,left=w.left,right=w.right,wn=w.wn,**z)
            if tag=='primary':
                Y.append(lnp(w,a))
                r['pred']=logsumexp(Y[-1])-np.log(n);r['frac']=(Y[-1]>0).mean()
            rec.append(r)
        if L:
            j=joint(L,m.depth)
            if Y:j['pred']=logsumexp(np.sum(Y,axis=0))-np.log(n)
            picks.append(dict(tag=tag,s=s,n=len(L),**j))
    d=pd.DataFrame(rec);b=pd.DataFrame(picks)
    if len(d):
        d.to_csv(F/f'visits_{s}.csv',index=False);b.to_csv(F/f'test_{s}.csv',index=False)
        print(d[d.tag=='primary'][['cy','s','mid','nin','n','depth','lo','hi','pred','frac']].round(4).to_string(index=False),flush=True)
        print(b[['tag','s','n','joint_dep','joint_se','z','atref','pred']].round(3).to_string(index=False),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='seal':print(seal()['times'],flush=True);continue
        key,num=arg.split(':')
        try:dict(get=fetch,test=test)[key](int(num))
        except Exception:print_exc()
