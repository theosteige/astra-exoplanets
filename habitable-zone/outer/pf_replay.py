"""Verify and reconstruct the time-only APF/PFS inventory. No science query path."""
from pf_split import *
import tempfile,shutil,subprocess,sys,argparse
ROOT=Path(__file__).resolve().parent
OUTPUT='overlap.csv count.csv geometry.csv proposals.csv phase.csv.gz parts.csv distance.csv stability.csv.gz'.split()
def run():
    os.chdir(ROOT);p=argparse.ArgumentParser();p.add_argument('--local',action='store_true');args=p.parse_args()
    files=json.loads(Path('pf_manifest.json').read_bytes())['files']
    for n,h in files.items():
        f=Path(n)
        if not f.resolve().is_relative_to(ROOT)or dig(f)!=h:raise ValueError(n)
    authorized=authorize(CODE);assert len(authorized)==9 and len(times())==930
    assert len(subset())==84 and len(subset('reserve'))==64 and not (F/'discovery').exists()
    assert all(x['inst']=='APF'for x in subset()+subset('reserve'))
    print('PASS metadata only, 930 identifiers. No measured velocities in this experiment.',flush=True)
    if not args.local:return
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.pf-replay-')as tmp:
        work=Path(tmp)
        for path in files:
            p=Path(path)
            if p.parent==F and p.name in OUTPUT:continue
            dest=work/p;dest.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,dest)
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',TMPDIR=str(work),XDG_CACHE_HOME=str(work),OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1')
        subprocess.run([sys.executable,'-B','-c','import pf_join,pf_window,pf_split;pf_join.main();pf_window.run();pf_split.prep()'],cwd=work,check=True,env=env)
        for key in OUTPUT:
            x=F/key;y=work/x
            if dig(x)==dig(y):continue
            a,b=read(x),read(y)
            if len(a)!=len(b):raise ValueError(key)
            for r,s in zip(a,b):
                if set(r)!=set(s):raise ValueError(key)
                for k,v in r.items():
                    if v!=s[k] and not np.isclose(num(v),num(s[k]),atol=1.e-8,rtol=2.e-7):raise ValueError((key,k))
    print('PASS replay, all eight derived tables')
if __name__=='__main__':run()
