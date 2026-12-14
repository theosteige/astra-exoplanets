"""Reproduce the SPIRou survey from local static metadata and discovery-only header projections."""
import sys,os,tempfile,subprocess,shutil,argparse
from sp_audit import *
ROOT=Path(__file__).resolve().parent
WORK=[('sp_positions.join','options.csv sources.csv'),('sp_identity.py','identities.csv'),
      ('sp_split.py','overlap_dates.csv allocation.csv.gz allocation_counts.csv'),('sp_power.py','stars.csv power.csv'),
      ('sp_fixture.py','synthetic.csv'),('sp_audit.py','acquisition.csv.gz versions.csv'),('sp_reduce.py','qc.csv reduction.csv'),
      ('sp_controls.py','controls.csv.gz control_parts.csv'),('sp_scan.py','algebra.csv.gz powergrid.csv.gz peaks.csv.gz null.csv.gz stress.csv.gz proxies.csv.gz deletion.csv.gz subsets.csv.gz injections.csv.gz results.csv'),
      ('sp_modes.py','paired.csv common.csv'),('sp_aliases.py','expanded.csv alternatives.csv.gz phase.csv'),('sp_summary.py','precision.csv recovery.csv'),('sp_clock.py','clock.csv conjunction.csv calendar.csv.gz')]
def compare(x,y):
    if dig(x)==dig(y):return
    a,b=read(x),read(y)
    if len(a)!=len(b):raise ValueError('length '+str(x))
    for i,(r,s)in enumerate(zip(a,b)):
        if set(r)!=set(s):raise ValueError('fields '+str(x))
        for k,v in r.items():
            if v==s[k]:continue
            if k in ('key','source_id','tic','night','mjd','approx_bjd','decision','wanted','uri','id','id_digest'):raise ValueError((x.name,i,k,v,s[k]))
            try:v1=float(v);v2=float(s[k])
            except ValueError:raise ValueError((x.name,i,k,v,s[k]))
            if not np.isclose(v1,v2,atol=2.e-6,rtol=2.e-6,equal_nan=True):raise ValueError((x.name,i,k,v,s[k]))
def validate():
    files=raw(ROOT/'sp_manifest.json')['files']
    for k,h in files.items():
        f=Path(k)
        if not f.resolve().is_relative_to(ROOT)or dig(f)!=h:raise ValueError('release '+k)
    rows,idx=load();log,tab=audit(rows,idx)
    if len(rows)!=2407 or len(log)!=2407:raise ValueError('discovery scope')
    if min(num(v['arcsec'])for v in read(SP/'ridge.csv'))<=315. or min(num(v['separation'])for v in read(SP/'return19.csv'))<=400.:raise ValueError('guard')
    if raw(SP/'ridge.json')['result']!=dig(SP/'ridge.csv')or raw(SP/'return19.json')['result']!=dig(SP/'return19.csv'):raise ValueError('guard integrity')
    if len({q['star']for q in read(SP/'results.csv')})!=5:raise ValueError('coverage')
    print('PASS sealed identities and observations. 2,407 discovery products, 1,506 reserve and 874 conflict products closed.',flush=True)
    return files
def repeat(files,works=WORK):
    products={SP/v for _,outputs in works for v in outputs.split()}
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.sp-replay-')as tmp:
        w=Path(tmp)
        for name in files:
            q=Path(name)
            if q in products or q==SP/'allocation.json':continue
            out=w/q;out.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(q,out)
        env=dict(os.environ,TMPDIR=str(w),PYTHONDONTWRITEBYTECODE='1',XDG_CACHE_HOME=str(w),MPLCONFIGDIR=str(w),OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
        env.pop('HIST',None);env.pop('PYTHONPATH',None)
        # Every command runs against local approved products. Fail closed on an unexpected network path.
        runner="""import os,sys,runpy
def blocked(event,args):
    if event in ('socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('offline replay')
sys.addaudithook(blocked)
if sys.argv[1]=='sp_positions.join':
    from sp_positions import join
    join()
else:runpy.run_path(sys.argv[1],run_name='__main__')
"""
        for i,(entry,outputs)in enumerate(works):
            if entry=='sp_fixture.py':shutil.copyfile(SP/'allocation.json',w/SP/'allocation.json')
            subprocess.run([sys.executable,'-B','-c',runner,entry],cwd=w,check=True,env=env,stdout=subprocess.DEVNULL)
            for name in outputs.split():
                f=SP/name;compare(f,w/f)
                if dig(f)!=dig(w/f):shutil.copyfile(f,w/f)
            print('PASS',entry,len(outputs.split()),'output tables',flush=True)
    print('PASS replay of '+str(len(products))+' tables. No network access.',flush=True)
def run():
    os.chdir(ROOT)
    parser=argparse.ArgumentParser();parser.add_argument('--local',action='store_true');args=parser.parse_args()
    files=validate()
    if args.local:repeat(files)
if __name__=='__main__':run()
