"""Replay from frozen, portable D header projections. No network or external paths."""
import os,sys
for k in ['OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import argparse,json,shutil,tempfile,subprocess
JVROOT=Path(__file__).resolve().parent
def blocked(event,args):
    if event in ('socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('offline replay')
sys.addaudithook(blocked)
from jv_audit import *
OUTPUT='peaks controls transfer control687 alternatives diagnostics window competitors segments stress influence null eligibility injections summary'.split()
def compare(x,y):
    if dig(x)==dig(y):return
    a,b=read(x),read(y)
    if len(a)!=len(b):raise ValueError('changed rows '+str(x))
    for i,(m,n)in enumerate(zip(a,b)):
        if set(m)!=set(n):raise ValueError('changed fields '+str(x))
        for k,u in m.items():
            if n[k]==u:continue
            if k in ('key','star','id','night','n','mode','reduction','sign','advance','rank','nights','N','arm'):raise ValueError((x.name,i,k))
            try:v,w=float(u),float(n[k])
            except ValueError:raise ValueError((x.name,i,k))
            if not np.isclose(v,w,atol=2.e-6,rtol=2.e-6,equal_nan=True):raise ValueError((x.name,i,k,v,w))
def verify():
    m=json.loads((JVROOT/'jv_manifest.json').read_bytes())
    if m['allocation']!=LOCK:raise ValueError('misbound')
    for p,d in m['files'].items():
        f=Path(p)
        if f.is_symlink()or not f.resolve().is_relative_to(JVROOT) or dig(f)!=d:raise ValueError('digest '+p)
    audit()
    print('PASS',len(m['files']),'checksums',flush=True)
    return m['files']
def replay(files):
    products={JV/'D_results'/(k+'.csv')for k in OUTPUT}
    startup="""import sys,runpy
def no_network(event,args):
    if event in ('socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('offline replay')
sys.addaudithook(no_network)
sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0],run_name='__main__')
"""
    with tempfile.TemporaryDirectory(dir=JVROOT,prefix='.jv-')as tmp:
        w=Path(tmp)
        for path in files:
            f=Path(path)
            if f in products:continue
            dest=w/f;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,dest)
        env=dict(os.environ,TMPDIR=tmp,XDG_CACHE_HOME=tmp,MPLCONFIGDIR=tmp,PYTHONDONTWRITEBYTECODE='1')
        for k in ['HIST','PYTHONPATH']:env.pop(k,None)
        for cmd in [('sj_power.py',),('jv_power.py',),('jv_fetch.py','--verify',LOCK),('jv_sim.py',),('jv_audit.py',),('jv_search.py',LOCK)]:
            subprocess.run([sys.executable,'-B','-c',startup,*cmd],cwd=w,env=env,stdout=subprocess.DEVNULL,check=True)
            print('PASS',cmd[0],flush=True)
        for f in sorted(products):compare(f,w/f)
        print('PASS regenerated',len(products),'D result tables. No network access.',flush=True)
if __name__=='__main__':
    os.chdir(JVROOT)
    parser=argparse.ArgumentParser();parser.add_argument('--local',action='store_true')
    args=parser.parse_args();files=verify()
    if args.local:replay(files)
