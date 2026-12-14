"""Rebuild KPF time-only simulations and verify the signed public metadata receipts offline."""
from kp_summary import *
import sys,subprocess,tempfile,shutil,argparse
ROOT=Path(__file__).resolve().parent
A='distance.csv phase.csv.gz proposals.csv.gz prospects.csv'.split()
B='islands.csv summary.csv'.split()
def compare(x,y):
    if dig(x)==dig(y):return
    a,b=read(x),read(y)
    if len(a)!=len(b):raise ValueError('row count')
    for i,(r,s)in enumerate(zip(a,b)):
        if set(r)!=set(s):raise ValueError('schema')
        for k,v in r.items():
            if v!=s[k]and not np.isclose(num(v),num(s[k]),atol=1.e-8,rtol=2.e-8):raise ValueError((x.name,i,k))
def run():
    os.chdir(ROOT)
    p=argparse.ArgumentParser();p.add_argument('--local',action='store_true');args=p.parse_args()
    files=raw(Path('kp_manifest.json'))['files']
    for name,h in files.items():
        q=Path(name)
        if not q.resolve().is_relative_to(ROOT)or dig(q)!=h:raise ValueError(name)
    audit()
    assert len(raw(P/'public/claims.json'))==6 and raw(P/'public/reports.json')['queries']==6
    print('PASS seven signed metadata/calibration allocations, 18 science availability probes, calibration identity and schema.',flush=True)
    if not args.local:return
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.kp-replay-')as tmp:
        w=Path(tmp)
        for f in files:
            q=Path(f)
            if q.parent==P and q.name in A+B:continue
            out=w/q;out.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(q,out)
        env=dict(os.environ,TMPDIR=str(w),PYTHONDONTWRITEBYTECODE='1',XDG_CACHE_HOME=str(w),OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
        for entry,outputs in [('kp_screen.py',A),('kp_summary.py',B)]:
            subprocess.run([sys.executable,'-B',entry],cwd=w,check=True,env=env)
            for name in outputs:
                x=P/name;y=w/x
                compare(x,y)
                if dig(x)!=dig(y):shutil.copyfile(x,y)
    print('PASS local replay, six derived tables. No science measurements.')
if __name__=='__main__':run()
