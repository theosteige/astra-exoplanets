"""Offline replay for ESO discovery headers and the public metadata allocation."""
import sys,os,tempfile,subprocess,shutil,argparse
from nr_metrics import *
ROOT=Path(__file__).resolve().parent
WORK=[('nr_join.py','safety.csv.gz checked_nights.csv'),('nr_split.py','allocation.csv.gz groups.csv counts.csv'),
      ('nr_power.py','power.csv'),('nr_fixture.py','synthetic.csv'),
      ('nr_reduce.py','qc.csv.gz pipelines.csv reduction.csv'),('nr_controls.py','controls.csv.gz'),
      ('nr_search.py','algebra.csv.gz null.csv.gz peaks.csv.gz injections.csv.gz stress.csv.gz proxy.csv.gz delete.csv.gz parts.csv.gz'),
      ('nr_metrics.py','acquisition.csv.gz precision.csv.gz recovery.csv.gz expanded.csv.gz aliases.csv.gz sampling.csv.gz'),
      ('nr_profiles.py','quality.csv.gz within.csv.gz selection.csv.gz profile_corr.csv.gz')]
def compare(x,y):
    if dig(x)==dig(y):return
    a,b=read(x),read(y)
    if len(a)!=len(b):raise ValueError('length '+str(x))
    for i,(r,s)in enumerate(zip(a,b)):
        if set(r)!=set(s):raise ValueError('fields '+str(x))
        for k,v in r.items():
            if v==s[k]:continue
            if k in ('key','source_id','tic','night','mjd','approx_bjd','decision','wanted','uri','id','id_digest','uid_hash','uid','block','arm','role','instrument','header_sha','archive','header','nread','inst','decision','outcome'):raise ValueError((x.name,i,k,v,s[k]))
            try:v1=float(v);v2=float(s[k])
            except ValueError:raise ValueError((x.name,i,k,v,s[k]))
            if not np.isclose(v1,v2,atol=2.e-6,rtol=2.e-6,equal_nan=True):raise ValueError((x.name,i,k,v,s[k]))
def validate():
    files=raw(ROOT/'nr_manifest.json')['files']
    for k,h in files.items():
        f=Path(k)
        if not f.resolve().is_relative_to(ROOT)or dig(f)!=h:raise ValueError('release '+k)
    rows,idx=load();log,used=audit(rows,idx)
    a=read(N/'allocation.csv.gz')
    if Counter(v['arm']for v in a)!=dict(D=614,R=254,S=275):raise ValueError('allocation')
    if len(rows)!=614 or len(log)!=614 or any(v['arm']!='D'for v in idx.values()):raise ValueError('scope')
    n={r['night']for r in a if r['arm']=='D'};other={r['night']for r in a if r['arm']=='R'}
    if n&other or len(n)!=124 or len(other)!=58:raise ValueError('role collision')
    if len({z['star']for z in read(N/'peaks.csv.gz')})!=3:raise ValueError('science coverage')
    print('PASS 614 ESO discovery headers and receipts. 254 ESO and 275 SPIRou products stay closed.',flush=True)
    return files
def repeat(files,works=WORK):
    products={N/v for _,outputs in works for v in outputs.split()}
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.nr-replay-')as tmp:
        w=Path(tmp)
        for name in files:
            q=Path(name)
            if q in products or q==N/'allocation.json':continue
            out=w/q;out.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(q,out)
        env=dict(os.environ,TMPDIR=str(w),PYTHONDONTWRITEBYTECODE='1',XDG_CACHE_HOME=str(w),MPLCONFIGDIR=str(w),OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
        env.pop('HIST',None);env.pop('PYTHONPATH',None)
        # Every command runs against local approved products. Fail closed on an unexpected network path.
        runner="""import os,sys,runpy
def blocked(event,args):
    if event in ('socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('offline replay')
sys.addaudithook(blocked)
runpy.run_path(sys.argv[1],run_name='__main__')
"""
        for i,(entry,outputs)in enumerate(works):
            if entry=='nr_fixture.py':shutil.copyfile(N/'allocation.json',w/N/'allocation.json')
            subprocess.run([sys.executable,'-B','-c',runner,entry],cwd=w,check=True,env=env,stdout=subprocess.DEVNULL)
            for name in outputs.split():
                f=N/name;compare(f,w/f)
                if dig(f)!=dig(w/f):shutil.copyfile(f,w/f)
            print('PASS',entry,len(outputs.split()),'output tables',flush=True)
    print('PASS replay of '+str(len(products))+' tables. No network access.',flush=True)
def run():
    os.chdir(ROOT)
    parser=argparse.ArgumentParser();parser.add_argument('--local',action='store_true');args=parser.parse_args()
    files=validate()
    if args.local:repeat(files)
if __name__=='__main__':run()
