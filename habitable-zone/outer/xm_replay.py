"""Verify the signed role lists and repeat the discovery scan offline."""
import os,sys
for var in ('VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[var]='1'
def offline(event,args):
    if event in {'socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'}:raise RuntimeError('network disabled')
sys.addaudithook(offline)
import subprocess,tempfile,shutil
from xm_package import *
ROOT=Path(__file__).resolve().parent
SECOND='9082e65f3d3f52a6da11c4e3b896d4b2f6da76e48ace52b9dbee6a030730a132'
def validated():
    u=json.loads(Path('xm_manifest.json').read_bytes())
    if u['timing']!=AUTH or u['allocation']!=DISC or u['discovery']!=SECOND:raise ValueError('manifest')
    for k,h in u['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.resolve().is_relative_to(ROOT)or dig(p)!=h:raise ValueError('checksum '+k)
    obs=opened(DISC,SECOND)
    if len(roles())!=2321 or len(desired())!=564:raise ValueError('role list')
    print('PASS',len(u['files']),'checksums and D row counts',sorted((k,len(v))for k,v in obs.items()),flush=True)
    return u['files']
def diff(f,g):
    if dig(f)==dig(g):return
    a,b=read(f),read(g)
    if len(a)!=len(b):raise ValueError(f)
    for j,(x,y)in enumerate(zip(a,b)):
        if list(x)!=list(y):raise ValueError((f,j))
        for k,v in x.items():
            if v==y[k]:continue
            if k in ('arm','role','veto','sign','id','rank','trigger','ok','pass_star','source','mode','zsign'):raise ValueError((f,j,k))
            if not np.isclose(float(v),float(y[k]),rtol=2.e-6,atol=2.e-6,equal_nan=True):raise ValueError((f,j,k,v,y[k]))
def run(files):
    outputs={Path(x)for x in files if Path(x).parent in (XM/'analysis',XM/'diagnostics')}
    runner="""import runpy,sys
def offline(event,args):
    if event in {'socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'}:raise RuntimeError('network disabled')
sys.addaudithook(offline)
sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0],run_name='__main__')
"""
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.xm-replay-')as temp:
        root=Path(temp)
        for name in files:
            p=Path(name)
            if p in outputs:continue
            dst=root/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
        env=dict(os.environ,TMPDIR=temp,XDG_CACHE_HOME=temp,MPLCONFIGDIR=temp,PYTHONDONTWRITEBYTECODE='1')
        for k in ('PYTHONPATH','HIST'):env.pop(k,None)
        cmds=[('xm_dates.py','verify',AUTH),('xm_precheck.py',),('xm_roles.py',),('xm_extended.py',),('xm_release.py','check',DISC,SECOND),('xm_sim.py',),('xm_scan.py',DISC,SECOND)]
        if (root/'xm_post.py').exists():cmds.append(('xm_post.py',))
        for args in cmds:
            subprocess.run([sys.executable,'-B','-c',runner,*args],cwd=root,env=env,check=True,stdout=subprocess.DEVNULL)
            print('PASS',args[0],flush=True)
        for p in sorted(outputs):diff(p,root/p)
        print('PASS',len(outputs),'freshly generated tables with network disabled',flush=True)
if __name__=='__main__':
    os.chdir(ROOT)
    p=argparse.ArgumentParser();p.add_argument('--local',action='store_true');args=p.parse_args()
    data=validated()
    if args.local:run(data)
