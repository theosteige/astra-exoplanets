"""Seal a four-sector fit before detailed inspection of other dates."""
from tic425_fit import *
import datetime
LOCK=HOME/'prediction.json'
def seal():
    assert not LOCK.exists()
    f=sorted(HOME.glob('j0_main_*.parquet'))
    assert len(f)==4
    fs=f+[Path('reports/2215_plan.md'),Path('src/tic425_fit.py'),Path('src/multi_series.py'),Path('src/multi_fit.py'),Path(__file__),R/'extra_sectors/X_lock.csv',R/'visits'/(KEY+'.json')]+[cache(T,s)for s in SECS]
    a=samples()
    q=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),paths=[str(x)for x in f],sha256={str(x):sha(x.read_bytes())for x in fs},
      data={k:list(values(a[k]))for k in 'epoch period k b hours depth rho ingress'.split()},
      forecast={str(j):list(values(a.epoch+j*a.period))for j in range(-31,-24)})
    save(LOCK,json.dumps(q,indent=1).encode());print(q['data'],q['forecast'],flush=True)
def forecast():
    q=json.loads(LOCK.read_bytes())
    for k,h in q['sha256'].items():assert sha(Path(k).read_bytes())==h
    return pd.concat([pd.read_parquet(k)for k in q['paths']],ignore_index=True)
if __name__=='__main__':
    if not LOCK.exists():seal()
    print(len(forecast()))
