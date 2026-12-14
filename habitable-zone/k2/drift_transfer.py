"""Post-selection comparisons. No new observations, no event re-centering.

Use the original duration and epoch including anti-transits for selected stars.
Compare nearby 1 and 2 degree polynomial projected local templates, with
published EVEREST FCOR where a spent reduction exists and published K2SFF.
The reductions share essentially all photons and are not extra detections.
"""
from pathlib import Path
from collections import defaultdict
from types import SimpleNamespace as NS
import sys, json
import numpy as np
import pandas as pd
from drift_audit import authorize,tables,OUT,read,emit,pieces,measurements,CAD,STEP,phase,sha,centers
from drift_access import visit
from drift_kernel import mask
from drift_checkpoints import direct,local_fit
from imaged_kernel import prepare,locate,profile
import coherent_data as cd
from acquire import retrieve,paths
from search import series


TARGETS={'211879477','212021779'}
SPENT={'design/inputs.csv':'eb60ef00d6054bf3d612e82d04ba648e108f2baa8deb3809190b35b6d22e1a80',
       'design/coherent/products.csv':'c2998c1fbcddd546374cc3a3091520f9adf09d4d3ddccd69345c6361bdf66ff8',
       'design/coherent/split.json':'00b9884c0bf4d488ccb1fcb1f78c91e6f0a55f142da01df6133db67493e829b3'}


def extras(e,c,windows,ledger):
    assert e in TARGETS and c in (5,18)
    d={}
    p,m=paths(int(e),c)
    assert p.is_file() and m.is_file()
    b,rec=retrieve(int(e),c)
    row,=read('design/inputs.csv').query('epic==@e and code==@c').itertuples()
    assert row.rows_withheld==0 and sha(b)==row.sha256==rec['sha256']
    d['K2SFF']=series(b)
    ledger.append(dict(epic=e,campaign=c,mode='K2SFF',url=rec['url'],sha256=sha(b),first_utc=rec['time']))
    if e=='211879477':
        f=Path(f'archive/everest_light/{e}_{c}.npz')
        meta=json.loads(f.with_suffix('.json').read_bytes())
        assert sha(f.read_bytes())==meta['npz']
        raw,flag,reset=cd.original(int(e),c)
        assert (raw['K2SFF'][0]==d['K2SFF'][0]).all()
        ok=(flag&(8192|2048))==0
        d['FCOR']=tuple(a[ok]for a in raw['FCOR'])
        ledger.append(dict(epic=e,campaign=c,mode='FCOR',url=meta['url'],sha256=meta['sha256'],processed=meta['npz'],first_utc=meta['utc']))
    out={}
    for name,(t,y)in d.items():
        kept=mask(t,windows)
        out[name]=prepare(t[kept],y[kept],CAD)
    return out


def reductions(r,ledger):
    obs,windows=measurements(r)
    methods={mode:dict(pieces(obs,mode))for mode in ('main','wide','tight','single','pdc')}
    for c,s in obs:
        if r.epic in TARGETS:
            for mode,x in extras(r.epic,c,windows,ledger).items():methods.setdefault(mode,{})[c]=x
    return methods,obs


def aliases(a,r):
    # Alternate inter-visit cycle counts, and integer divisors, conditioned
    # only on the two endpoints of the original event list.
    yield 'original',a.p,a.t
    end=list(map(float,a.epoch_list.split()))
    base=end[-1]-end[0]
    tested=[a.p]
    for n in (2,3,4):
        yield 'division_'+str(n),a.p/n,a.t
        tested.append(a.p/n)
    for n in range(int(np.ceil(base/r.pem)),1+int(np.floor(base/r.prv))):
        p=base/n
        if min(abs(p-k)for k in tested)>.001:
            yield 'cycles_'+str(n),p,end[0]


def evaluate(digest):
    authorize(digest)
    for p,h in SPENT.items():assert sha(Path(p).read_bytes())==h
    cd.authorize(SPENT['design/coherent/split.json'])
    x=tables()[0]
    q=read(OUT/'correlated.csv')
    records=[];ledger=[];grids=[];traces=[]
    for r in x[x.epic.isin(TARGETS|{'211769146'})].itertuples():
        methods,obs=reductions(r,ledger)
        subset=q[(q.epic==r.epic)&q.leading]
        for a in subset.itertuples():
            for mode,points in methods.items():
                for kind,p,t in aliases(a,r):
                    hit=locate(list(points.values()),p,t,a.d)
                    grids.append(dict(epic=r.epic,group=a.group,mode=mode,sign=a.sign,
                       kind=kind,p=p,t=t,d=a.d,nominal_hz=r.prv<=p<=r.pem,**hit))
                    if kind!='original':continue
                    for c,s in points.items():
                        for tc in centers(s.t[0],s.t[-1],t,p):
                            v=local_fit(s.t,s.y,CAD,tc,a.d,p,a.sign,[])
                            records.append(dict(epic=r.epic,group=a.group,mode=mode,sign=a.sign,p=p,t=t,d=a.d,
                                camp=c,tc=tc,direct=a.sign*direct(s,tc,a.d),**v))
            for c,_ in obs:
                raw=visit(r.epic,c)
                t=raw['TIME']
                for tc in centers(np.nanmin(t),np.nanmax(t),a.t,a.p):
                    for k in np.where(abs(t-tc)<=1.35*a.d)[0]:
                        row=dict(epic=r.epic,group=a.group,camp=c,sign=a.sign,p=a.p,tc=tc,t=t[k],dt=(t[k]-tc)/CAD,
                                 quality=int(raw['SAP_QUALITY'][k]),u=raw['POS_CORR1'][k],v=raw['POS_CORR2'][k],
                                 raw=raw['SAP_FLUX'][k],raw_pdc=raw['PDCSAP_FLUX'][k])
                        for mode,g in methods.items():
                            s=g[c]
                            j=np.argmin(abs(s.t-t[k]))
                            if abs(s.t[j]-t[k])<.0005:row[mode]=s.y[j]
                        traces.append(row)
    assert len(ledger)==6
    emit(OUT/'extra_receipts.csv',pd.DataFrame(ledger))
    emit(OUT/'extra_cadences.csv',pd.DataFrame(traces))
    z=pd.DataFrame(records);g=pd.DataFrame(grids)
    emit(OUT/'extra_models.csv',z)
    emit(OUT/'extra_aliases.csv',g)
    print('Period scores, raw sign, no inversion')
    print(g[g.kind=='original'].pivot(index='group',columns='mode',values='z').round(2))
    a=z[(z.sign==1)&(z.group!=95)]
    print('Event scores, quadratic')
    print(a.pivot(index=['group','tc'],columns='mode',values='quad_snr').round(2))
    print(a.pivot(index=['group','tc'],columns='mode',values='quad_depth').round(1))


if __name__=='__main__':evaluate(sys.argv[1])
