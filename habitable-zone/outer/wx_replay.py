"""Offline checks of the separately registered follow-up, including the original failed discovery."""
from wx_score import *
from uv_replay import ROOT,repeat as run_original,same
import shutil,subprocess,sys,tempfile,argparse
FC='3f7082f091d58f40c6cf98dff83d7cec6d2a7f984671d432cd12aa8c8f132545'
def validate(check_values=True):
    files=raw(ROOT/'wx_manifest.json')['files']
    for k,h in files.items():
        p=Path(k)
        if not p.resolve().is_relative_to(ROOT)or dig(p)!=h:raise ValueError(k)
    check(FC)
    r=read(UV/'results/decisions.csv.gz')
    if len(r)!=3 or any(int(q['test_proposal'])for q in r):raise ValueError('original outcome')
    if check_values:
        rows=replay(FC,'science')
        if len(rows)!=264 or Counter(q['id']for q in rows)!={WOLF:103,CAL:161}:raise ValueError('assigned holdouts')
        if set(keyset())!={(q['id'],int(q['recno']))for q in rows}:raise ValueError('role')
    print('PASS forecast hashes and original three-host discovery null.',flush=True)
    return files
def close(a,b):
    if type(a)!=type(b):return False
    if isinstance(a,dict):return set(a)==set(b)and all(close(a[k],b[k])for k in a)
    if isinstance(a,list):return len(a)==len(b)and all(close(i,j)for i,j in zip(a,b))
    if isinstance(a,float):return np.isclose(a,b,rtol=1.e-6,atol=1.e-6,equal_nan=True)
    return a==b
def rerun(files):
    pred=[W/(tag+'.csv.gz')for tag in ('predictions','records','sampling','window','influence')]
    model=W/'models.json';results=sorted((W/'results').glob('*.csv.gz'));omit=set(pred+results+[FZ,model])
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.wolf-local-')as d:
        root=Path(d)
        for p in map(Path,files):
            if p in omit:continue
            f=root/p;f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,f)
        env=dict(os.environ,TMPDIR=str(root),XDG_CACHE_HOME=str(root),MPLCONFIGDIR=str(root),PYTHONDONTWRITEBYTECODE='1',
                 OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
        env.pop('HIST',None);env.pop('PYTHONPATH',None)
        def call(args):subprocess.run([sys.executable,'-B',*args],cwd=root,check=True,env=env,stdout=subprocess.DEVNULL)
        call(['wx_predict.py'])
        for f in pred:
            same(f,root/f)
            if dig(root/f)!=dig(f):shutil.copyfile(f,root/f)
        if not close(raw(model),raw(root/model)):raise ValueError('forecasts')
        if dig(model)!=dig(root/model):shutil.copyfile(model,root/model)
        print('PASS forecast models and 5 timing, sensitivity and alias tables.',flush=True)
        shutil.copyfile(FZ,root/FZ);call(['wx_score.py',FC])
        for f in results:same(f,root/f)
        if {p.name for p in results}!={p.name for p in (root/W/'results').glob('*.csv.gz')}:raise ValueError('output set')
        print('PASS',len(results),'prospective test tables. No network access.',flush=True)
def main():
    os.chdir(ROOT)
    parser=argparse.ArgumentParser();parser.add_argument('--local',action='store_true');parser.add_argument('--with-discovery',action='store_true')
    args=parser.parse_args();files=validate()
    if args.with_discovery:
        run_original({k:v for k,v in files.items()if not k.startswith(('wx_','wolf/'))})
    if args.local:rerun(files)
if __name__=='__main__':main()
