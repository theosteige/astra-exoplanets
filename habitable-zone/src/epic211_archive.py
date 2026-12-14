"""EPIC 211904757, signed independent tests. Run from the habitable-zone root."""
import numpy as np, pandas as pd
from pathlib import Path
import sys,hashlib,json,datetime,io
from functools import lru_cache
TOP=Path(__file__).resolve().parents[1]
K2=TOP/'k2/findings/secondary/211904757'
J=K2/'joint'
BASE=TOP/'reports/epic211904757'
R=BASE/'external'
RAW=Path('external_pixels/211904757')
PLAN=R/'prediction.json'
SEAL=PLAN.with_suffix('.sha256')
TIC=175264879
GID='660995883467817472'
RA,DEC=130.14671082072243,18.796492301973693
CONTROL=[
    ('HD 260655 b',307809773,2.76953,2459497.9102,1.15),
    ('HD 260655 c',307809773,5.70588,2459490.3646,.98),
    ('G 9-40 b',203214081,5.7459982,2459503.32682,1.693),
    ('K2-124 b',197221381,6.413651,2457142.18106,1.68),
    ('K2-264 b',184914317,5.840002,2458102.59177,1.884),
    ('K2-332 b',330621494,17.70632,2457156.420746,2.03)]
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def emit(q):return (json.dumps(q,indent=2,allow_nan=False)+'\n').encode()
def put(p,data):
    p.parent.mkdir(exist_ok=True,parents=True)
    if p.exists():
        if data!=p.read_bytes():raise ValueError(f'Existing file changed {p}')
        return
    with p.open('xb')as f:f.write(data)
def fn(tic):return f'tess2023315124025-s0072-{tic:016d}-0267-s_lc.fits'
def mass_k(m,c,p):
    return (2*np.pi*6.67430e-11/(86400*p))**(1./3.)*c*5.9722e24/(m*1.98847e30+c*5.9722e24)**(2./3.)
@lru_cache(None)
def draws(which='posterior'):
    if which.startswith('HD ')or which.startswith('G ')or which.startswith('K2-'):
        name,tic,p,e,d=next(r for r in CONTROL if r[0]==which)
        return np.array([e-2457000,p,d/24,.12,1000.])[:,None]
    z=pd.read_csv(J/(which+'.csv'),float_precision='round_trip').values.T.copy()
    z[0]-=2167.
    assert z.shape==(5,4096) and abs(np.median(z[1])-26.6715)<.0003
    return z
def profile(x,e,r):
    def prim(a):
        u=np.clip(abs(a),0.,.5)
        return np.sign(a)*(u-np.maximum(0.,u-(.5-r))**2/(2*r))
    return np.clip((prim(x+e*.5)-prim(x-e*.5))/e,0.,1.)
def template(t,ex,which='posterior',shift=0.,raw=False):
    # Epochs and exposure lengths in BTJD and days. Loss in ppm.
    z=draws(which)
    t=np.asarray(t)-shift
    ex=np.broadcast_to(ex,t.shape)
    j=np.rint((t-np.median(z[0]))/np.median(z[1])).astype(int)
    assert (j>=-1200).all() and (j<=500).all()
    out=np.zeros((len(t),len(z.T)))if raw else np.zeros(len(t))
    offset=t-np.median(z[0])-np.median(z[1])*j
    indices=np.flatnonzero(abs(offset)<.35+.0008*abs(j)+ex)
    for start in range(0,len(indices),128):
        k=indices[start:start+128]
        x=(t[k,None]-z[0]-z[1]*j[k,None])/z[2]
        s=profile(x,np.maximum(.000001,ex[k,None])/z[2],z[3])*z[4]
        out[k]=s if raw else s.mean(axis=1)
    return j,out
def radial(btjd,twin=False,which='posterior'):
    z=draws(which)
    return -np.sin((np.pi if twin else 2*np.pi)*((np.asarray(btjd)[:,None]-z[0])/z[1]))
def assert_inputs():
    assert __debug__ and sha(J/'posterior.csv')=='b4c8ec5194a9bb85ae1f125e4702a7531958e3eedd1ba1340b9cba57c000a0d8'
    assert sha(K2/'c16/result.json')=='66b1fcb535ca49f0496c6d8a85b33df37e753ea2301bddd98c08cbb3b03148da'
    for r in pd.read_csv(J/'posteriors.csv').itertuples():assert sha(J/(r.model+'.csv'))==r.sha256
def freeze():
    assert_inputs()
    assert not RAW.exists() and not SEAL.exists() and not PLAN.exists()
    levels=[.025,.16,.5,.84,.975]
    z=draws()
    v=[[j,*np.quantile(2457000.+z[0]+z[1]*j,levels)]for j in range(-1200,501)]
    p=R/'calendar.csv'
    put(p,pd.DataFrame(v,columns=['cycle','t025','t16','t50','t84','t975']).to_csv(index=False).encode())
    files=[p,R/'protocol.md',K2/'c16/result.json',K2/'c16/registration.json',*sorted(J.glob('*.csv'))]
    files.extend(TOP/'src'/(n+'.py')for n in ['epic211_archive','epic211_tess','get_lc','select_stars'])
    masses=[1.,3.,10.,317.83,13*317.83,75*317.83,100*317.83,.32*332946.]
    q=dict(epic=211904757,tic=TIC,gaia=GID,ra=RA,dec=DEC,ref_epoch=2017.5,utc=now(),
           withheld=['TESS sector 72', 'non-K2 archival epoch photometry, RVs, other time series'],
           sample='C5 and C18 exploration, C16 tested, predictions for new data use all eight events',
           times='BJD TDB',quantiles=levels,period=np.quantile(z[1],levels).tolist(),
           s72_event=v[1200+117],tess=fn(TIC),controls=CONTROL,
           critical_k_mps=[dict(mstar=m,mass_earth=c,k=mass_k(m,c,np.median(z[1])))for m in [.29,.323,.36]for c in masses],
           sha256={x.relative_to(TOP).as_posix():sha(x)for x in files})
    put(PLAN,emit(q));put(SEAL,(sha(PLAN)+'  '+PLAN.name+'\n').encode());check()
def check():
    if not __debug__:raise ValueError('Use normal Python')
    assert_inputs()
    assert sha(PLAN)==SEAL.read_text().split()[0]
    q=json.loads(PLAN.read_bytes())
    assert q['tic']==TIC and q['gaia']==GID and q['tess']==fn(TIC)
    for x,h in q['sha256'].items():assert sha(TOP/x)==h,x
    return q
if __name__=='__main__':
    if sys.argv[1]=='freeze':freeze()
    q=check()
    print(q['utc'],sha(PLAN),q['s72_event'])
