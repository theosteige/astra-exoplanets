"""Offline replay, including the time-only join and selector checks. Never retrieve reservations."""
from co_data import *
import tempfile,subprocess,shutil,sys,argparse
ROOT=Path(__file__).resolve().parent
WORK=[('co_join.py','availability.csv epochs.csv.gz'),('co_geometry.py','geometry.csv stellar.csv'),
      ('co_data.py','reduction.csv'),('co_controls.py','controls.csv signed.csv pimen.csv algebra.csv'),
      ('co_search.py','peaks.csv wild.csv.gz sensitivity.csv proxies.csv deletion.csv halves.csv injections.csv historical.csv intervals.csv.gz'),
      ('co_aliases.py','zeta_aliases.csv'),('co_edge.py','edge.csv')]
def compare(x,y):
    if dig(x)==dig(y):return
    a,b=read(x),read(y)
    if len(a)!=len(b):raise ValueError('row count')
    for i,(r,s)in enumerate(zip(a,b)):
        if set(r)!=set(s):raise ValueError('schema')
        for k,v in r.items():
            if v==s[k]:continue
            if k=='nuisance':
                if np.allclose([float(x)for x in v.split()],[float(x)for x in s[k].split()],atol=1.e-6,rtol=1.e-6):continue
            if not np.isclose(num(v),num(s[k]),atol=2.e-6,rtol=2.e-6):raise ValueError((x.name,i,k,v,s[k]))
def validate():
    m=raw(ROOT/'co_manifest.json')['files']
    for k,h in m.items():
        f=Path(k)
        if not f.resolve().is_relative_to(ROOT)or dig(f)!=h:raise ValueError(k)
    allowed(TIMELOCK);a=authorized(ALLOC);rows=audit(ALLOC)
    if any(len(t)!=size for t,size in zip(rows,[11401,954])):raise ValueError('release rows')
    if sorted(a,key=lambda x:(x['source'],int(x['record_id'])))!=read(C/'legacy.csv.gz'):raise ValueError('record identity')
    b=[x for x in read(C/'epochs.csv.gz')if int(x['eligible'])]
    if len(b)!=1392 or b!=read(C/'reserve.csv.gz'):raise ValueError('reserved identity')
    if any(int(x['n400'])or x['tic_hits']for x in read(C/'tailguard.csv')):raise ValueError('K2 guard')
    if len([r for r in read(C/'wild.csv.gz')if r['primary']=='1'and num(r['bonf5'])<.05])!=1:raise ValueError('primary result')
    print('PASS registrations and exact identities, 11,401 RVBank and 954 CLS discovery-only, 1,392 eligible ESO rows closed.',flush=True)
    return m
def run():
    os.chdir(ROOT)
    parser=argparse.ArgumentParser();parser.add_argument('--local',action='store_true');args=parser.parse_args()
    files=validate()
    if not args.local:return
    products={C/v for _,outputs in WORK for v in outputs.split()}
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.co-replay-')as tmp:
        w=Path(tmp)
        for name in files:
            q=Path(name)
            if q in products or q==C/'allocation.json':continue
            out=w/q;out.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(q,out)
        env=dict(os.environ,TMPDIR=str(w),PYTHONDONTWRITEBYTECODE='1',XDG_CACHE_HOME=str(w),MPLCONFIGDIR=str(w),OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
        env.pop('HIST',None);env.pop('PYTHONPATH',None)
        for i,(entry,outputs) in enumerate(WORK):
            if i==2:shutil.copyfile(C/'allocation.json',w/C/'allocation.json')
            subprocess.run([sys.executable,'-B',entry],cwd=w,check=True,env=env,stdout=subprocess.DEVNULL)
            for name in outputs.split():
                f=C/name;compare(f,w/f)
                if dig(f)!=dig(w/f):shutil.copyfile(f,w/f)
            print('PASS',entry,len(outputs.split()),'output tables',flush=True)
    print('PASS local replay of '+str(len(products))+' tables. Historical measurements only.')
if __name__=='__main__':run()
