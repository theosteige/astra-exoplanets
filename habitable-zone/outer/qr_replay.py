"""Verify the portable release or repeat nearby discovery only. Never request reserves."""
from qr_model import *
import argparse,tempfile,shutil,sys,subprocess
ROOT=Path(__file__).resolve().parent
OUTPUT='fits broad nulls recovery leave activity signs precision gp gp_best gp_nulls aliases phase_diagnostic power critical'.split()
def compare(f,g):
    if dig(f)==dig(g):return
    a=read(f);b=read(g)
    if len(a)!=len(b):raise ValueError('length '+f.name)
    for i,(u,v)in enumerate(zip(a,b)):
        if set(u)!=set(v):raise ValueError('columns '+f.name)
        for k in u:
            if u[k]==v[k]:continue
            x=num(u[k]);y=num(v[k])
            if not np.isfinite(x+y)or not np.isclose(x,y,atol=5.e-6,rtol=2.e-5):raise ValueError((f.name,i,k))
def audit():
    files=json.loads(Path('qr_manifest.json').read_bytes())['files']
    for n,h in files.items():
        f=Path(n)
        if not f.resolve().is_relative_to(ROOT)or dig(f)!=h:raise ValueError('digest '+n)
    roster=registered(ALLOC)
    for r,x,spec in roster:
        h=json.loads((Q/'discovery'/(r['id']+'.json')).read_bytes())
        assert h['allocation']==ALLOC and h['n']==len(x) and len(h['extracted'])==64
    if not all(x['status']==200 for x in json.loads((Q/'selectors.json').read_bytes())):raise ValueError('selector status')
    print('verified locks, discovery roster and signed selector counts',sum(len(x)for _,x,_ in roster),'measurements',flush=True)
    return files,roster
def run():
    os.chdir(ROOT)
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['verify','local','public'],default='verify')
    p.add_argument('--source',type=Path,default=ROOT.parent);args=p.parse_args()
    files,roster=audit()
    if args.mode=='verify':return
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.qr-replay-')as tmp:
        w=Path(tmp)
        for n in files:
            if Path(n).stem in OUTPUT and Path(n).parent==Q:continue
            f=w/n;f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(n,f)
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',TMPDIR=str(w),MPLCONFIGDIR=str(w),XDG_CACHE_HOME=str(w),
                 OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
        def command(*v):subprocess.run([sys.executable,'-B',*v],env=env,cwd=w,check=True)
        if args.mode=='public':command('qr_fetch.py',ALLOC)
        for r,x,_ in roster:
            rel=Q/'discovery'/(r['id']+'.csv');meta=json.loads(rel.with_suffix('.json').read_bytes())
            if args.mode=='local':
                src=args.source.resolve()/rel
                if not src.resolve().is_relative_to(args.source.resolve())or dig(src)!=meta['extracted']:raise ValueError(rel)
                shutil.copyfile(src,w/rel)
            f=w/rel;new=json.loads(f.with_suffix('.json').read_bytes())
            if new['url']!=meta['url']or dig(f)!=meta['extracted']:raise ValueError('changed records '+rel.name)
            if {q['recno'] for q in read(f)}!={q['recno']for q in x}:raise ValueError('unexpected records')
        for n in ['qr_scan.py','qr_activity.py','qr_power.py']:command(n)
        for n in OUTPUT:compare(Q/(n+'.csv'),w/Q/(n+'.csv'))
        print('verified all',len(OUTPUT),'derived tables')
        print('PASS',args.mode)
if __name__=='__main__':run()
