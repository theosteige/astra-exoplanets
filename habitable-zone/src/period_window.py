"""Select recoverable TESS discovery caches by predicted joint detection power.

Use exact D metadata already examined. Other roles enter through the sector
list and nominal public spacecraft sector midpoints only. No target cadence
or quality from a reserved sector enters this model.
"""
import numpy as np,pandas as pd,json,sys,datetime
from pathlib import Path
from functools import lru_cache
from scipy.special import ndtr
import coherent_plan as cp, period_grid as pg, tess_receipts as tr
from coherent_plan import D,W,ROOT,H,freeze,js,csv,unpack
SEED=9581643
N=1536
@lru_cache(None)
def nominal():
    import tess_stars2px as tp
    sc=tp.TESS_Spacecraft_Pointing_Data()
    return dict(zip(map(int,sc.sectors),map(float,sc.midtimes-2457000.)))
def visits(r,h):
    assert r.wave=='restore' and h['tic']==r.tic and h['typ']=='spoc' and h['h']==r.hash
    xs=h['m']
    d=unpack(r.sectors)-unpack(r.reserve)
    assert d=={u['SECTOR']for u in xs}and len(d)==len(xs)
    test=unpack(r.reserve)
    ext=unpack(r.late_only)
    assert not test&ext and not d&(test|ext)
    meta=[]
    for a in xs:
        c=a.get('CROWDSAP')
        cov=float(c)if c and 0<c<=1 else .8
        cd=a.get('CDPP1_0')
        sig=float(cd)if cd and 20<cd<1.e5 else r.hrnoise
        length=a['TSTOP']-a['TSTART']
        assert np.isfinite(length) and 0<length<(61 if a["SECTOR"] in (97,98)else 45)
        frac=np.clip(a['nbin']/(180*length),0,1)
        meta.append((a['SECTOR'],a['TSTART'],a['TSTOP'],sig,cov,frac))
    return np.asarray(meta),test,ext
def chance(r,h):
    rng=np.random.default_rng(SEED+r.tic)
    a,test,ext=visits(r,h)
    noise=max(.65*r.hrnoise,np.median(a[:,3]))
    crowd=np.median(a[:,4])
    p=np.exp(rng.uniform(np.log(r.prv*1.02),np.log(r.pem*.98),N))
    b=rng.uniform(0,.92,N)
    epoch=rng.uniform(size=N)*p+1500.
    dur=r.td*np.cbrt(p/r.prg)*np.sqrt(1-b*b)
    g=nominal()
    def count(lo,hi,rate):
        # Apply one random duty draw for every opportunity, not every sector.
        n=np.maximum(0,np.floor((hi-epoch)/p)-np.ceil((lo-epoch)/p)+1).astype('i4')
        return rng.binomial(n,np.clip(rate,0.,1.))
    de=np.zeros(N,dtype=int);dl=np.zeros(N,dtype=int)
    de2=np.zeros(N);dl2=np.zeros(N)
    sed=np.zeros(N,dtype=int)
    for k,start,end,sigma,c,t in a:
        n=count(start+.25,end-.25,.91*t)
        de+=n;sed+=n>0
        de2+=n/max(.65*noise,sigma)**2
    for k in sorted(test|ext):
        half=26.2 if k in (97,98)else 12.4
        n=count(g[k]-half,g[k]+half,.76 if half>13 else .82)
        dl+=n;dl2+=n/(noise*(1. if k in test else 1.65))**2
    full=(de>=3)&(dl>=2)&(sed>=2)
    fac=r.d1*np.sqrt(.76*dur)
    zz=fac*np.sqrt(de2);zh=fac*np.sqrt(dl2)
    def power(rad):return full*ndtr(zz*rad**2-7.15)*ndtr(zh*rad**2-4.5)
    p1,p13,p16,p22=[power(k)for k in (1.,1.3,1.6,2.2)]
    # Fixed scheduling heuristic. Penalize highly diluted, astrometrically
    # suspect, high-cost or previously triggered systems. No fit to H.
    frac=np.mean(full)
    geom=.00465047*r.rad/np.cbrt(r.mass*(p/365.25)**2)
    rank=np.mean(geom*(.16*p1+.38*p13+.33*p16+.13*p22))*crowd**2
    rank*=min(1.,(1.15/r.ruwe)**5)/(1.+.35*min(4.,r.ntce))
    rank*=1./np.power(1+len(a)/12.,.60)
    return dict(tic=r.tic,score=rank,coverage=frac,one=p1.mean(),small=p13.mean(),rock=p16.mean(),
                larger=p22.mean(),cdpp=noise,crowd=crowd,nobs=len(a),nreturn=len(test),
                nextra=len(ext),bytes=sum(u['bytes']for u in h['m']),cache_bytes=h['n'],
                dstart=min(a[:,1]),dend=max(a[:,2]),evidence=h['h'])
def records(t):
    by=t.set_index('tic')
    for name,group in t.groupby('record'):
        path=ROOT/name
        assert path.is_relative_to(ROOT/'survey/receipts') and '..' not in path.parts
        ids=set(group.tic)
        for a in tr.catalog(path):
            if a['typ']!='spoc' or a['tic']not in ids: continue
            k=a['tic']
            assert by.at[k,'hash']==a['h']
            ids.remove(k)
            yield a
        assert not ids
def register():
    t=pg.stars().query("wave=='restore'")
    stars={r.tic:r for r in t.itertuples(index=False)}
    items=[]
    for h in records(t):
        r=stars[h['tic']]
        items.append(chance(r,h))
    q=pd.DataFrame(items).sort_values(['score','tic'],ascending=[False,True],kind='stable')
    assert set(q.tic)==set(stars) and len(q)==len(stars) and np.isfinite(q.score).all()
    q['eligible']=(q.crowd>=.80)&(q.coverage>=.12)&(q.nobs>=3)&(q.rock>=.07)
    q['priority']=q.eligible.cumsum().where(q.eligible,0)
    q['batch']=((q.priority-1)//100).where(q.eligible,-1)
    out=D/'preselection'
    for name,b in [('probabilities.csv.gz',csv(q)),('calendar.csv',pd.DataFrame(sorted(nominal().items()),columns=['sector','midpoint']).to_csv(index=False,float_format='%.8f').encode())]:
        freeze(out/name,b)
    by=q[q.eligible].groupby('batch').agg(stars=('tic','size'),sectors=('nobs','sum'),source=('bytes','sum'),cache=('cache_bytes','sum'),small=('small','mean'),rock=('rock','mean'))
    print(by.head(8).round(3))
    meta=dict(split=pg.BASE,script=H(__file__),seed=SEED,N=N,stars=len(q),eligible=int(q.eligible.sum()),
        source='Nominal sector timestamps with random duty and empirical discovery noise only. This ranks acquisition, not discovery.',
        order='Ascending batch, then priority. Log failed retrievals. Do not condition this order on any held-out result.',
        inputs={p.name:H(p) for p in [out/'calendar.csv',out/'probabilities.csv.gz']})
    if not (out/'order.json').exists():freeze(out/'order.json',js(dict(meta,utc=cp.current())))
    m=json.loads((out/'order.json').read_bytes());m.pop('utc')
    assert m==meta
    print('eligibility',len(t),int(q.eligible.sum()),H(out/'order.json'))
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    register()

