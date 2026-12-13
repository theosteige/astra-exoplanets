"""Independent field control stars on the same TESS detector.
Select by separation and brightness only. Align by cadence number, with
original archive hashes retained. Six-minute means including missing data.
"""
from multi_residual import *
from lightcurves import readproduct,sha,save,guard
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
from scipy.stats import norm
import io
P=U/'peers';P.mkdir(exist_ok=True)
C=Path('data/focused/peers');C.mkdir(exist_ok=True)
FIELDS=['PDCSAP_FLUX','SAP_FLUX','SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2']
EXTRA={(A,36):[2292.514],(A,37):[2308.83142],(A,63):[3034.31254],(J,81):[3532.45362],(J,14):[1709.99654],(J,41):[2444.19],(J,82):[3554.61]}
@lru_cache(1)
def coords():
    return pd.read_parquet('data/index/coordinates.parquet')
def field(t,s,n=48):
    meta=ps.header(t,s)
    q=coords()
    u=q[(q.camera==meta['CAMERA'])&(q.ccd==meta['CCD'])&(q.sector==s)&(q.tic!=t)&q.tmag.between(7.5,12.6)].copy()
    u=u.drop_duplicates('tic')
    u['dx']=(u.ra-meta['RA_OBJ'])*np.cos(np.deg2rad(u.dec));u['dy']=u.dec-meta['DEC_OBJ']
    u['sep']=np.hypot(u.dx,u.dy)
    u=u[u.sep>.067]
    u['cost']=u.sep+.30*abs(u.tmag-9.5)
    u=u.nsmallest(n,'cost').reset_index(drop=True)
    r=pd.read_parquet(f'data/index/s{s:04d}.parquet')
    return u.merge(r[['tic','file']],on='tic',how='inner')
def dates(t,s):
    return sorted([v[0]for v in drops(t,s,'tp')]+EXTRA.get((t,s),[]))
def extract(t,s,times,group=3):
    v=lc(t,s)
    cad=v.a['CADENCENO'].astype('i8')
    idx=np.arange(len(cad)//group*group).reshape(-1,group)
    ok=(np.ptp(cad[idx],axis=1)==group-1)
    time=np.mean(v.t[idx],axis=1)
    keep=ok&(np.min(abs(time[:,None]-np.array(times)),axis=1)<1.32)
    ic=idx[keep]
    if len(ic)==0:raise ValueError((t,s,times))
    ids=cad[ic]
    def extract_star(a):
        jc=np.searchsorted(a['CADENCENO'],ids)
        ii=jc.clip(0,len(a['TIME'])-1)
        valid=(a['CADENCENO'][ii]==ids)&(a['QUALITY'][ii]==0)
        y=[]
        for k in FIELDS:
            x=a[k][ii].astype(float)
            ok=valid&np.isfinite(x)
            den=ok.sum(1)
            y.append(np.where(den>=max(group-1,1),np.where(ok,x,0).sum(1)/np.maximum(den,1),np.nan))
        return np.stack(y).astype('f4')
    return time[keep],ic,extract_star
def one(t,s,custom_times=None):
    f=C/f'{t}_{s}.npz'
    if f.exists():return
    guard()
    d=field(t,s)
    tm=dates(t,s) if custom_times is None else custom_times
    if not tm:return
    x,ic,view=extract(t,s,tm)
    v=lc(t,s);seq=[view(v.a)]
    def get(z):
        arg=(int(z.tic),s,z.file);p=cache(z.tic,s)
        try:
            if p.exists():
                with np.load(p) as b:a=dict(b)
                info=json.loads(p.with_suffix('.json').read_bytes())
            else:a,info=readproduct(arg)
            if (info['CAMERA'],info['CCD'])!=(z.camera,z.ccd):raise ValueError('detector mismatch')
            return view(a),info
        except Exception as e:
            print('FAIL',t,s,z.tic,str(e)[:82],flush=True)
            return None,None
    with ThreadPoolExecutor(3)as pool:
        stamps=[];keep=[]
        for j,(a,h)in enumerate(pool.map(get,d.itertuples())):
            if a is None:continue
            seq.append(a);stamps.append(h);keep.append(j)
    if len(seq)<10:raise ValueError(('insufficient controls',t,s,len(seq)))
    d=d.iloc[keep]
    b=io.BytesIO();np.savez_compressed(b,time=x,ic=ic,data=np.stack(seq),tics=np.r_[t,d.tic],fields=np.asarray(FIELDS))
    stats=dict(tic=t,sec=s,times=tm,sha=sha(b.getvalue()),source=stamps)
    save(f.with_suffix('.json'),json.dumps(stats,default=str).encode())
    d.to_csv(f.with_suffix('.csv'),index=False)
    save(f,b.getvalue())
    print('saved',t,s,len(seq)-1,len(x),len(b.getvalue()),round(d.sep.median(),2),flush=True)
def gather_all():
    work=[(A,90),(J,14),(J,81),(A,63),(A,37),(A,36),(J,41),(J,54),(J,74),(A,100),(J,82)]
    work.extend((B,s)for s in star(B).secs)
    for t,s in work:one(t,s)
if __name__=='__main__':gather_all()

