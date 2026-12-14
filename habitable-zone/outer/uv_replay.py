"""Offline, single-worker replay from the identity-only roster and signed discovery projections."""
from uv_extract import *
import sys,argparse,tempfile,subprocess,shutil
ROOT=Path(__file__).resolve().parent
DISC='d3ab22985936fc6c85f7ae6e816ec2f0c5c22108238b588b70b2e259d5978d86'
DATES='legacy_mask.csv.gz blocked.csv.gz raw_matching.csv.gz prior_dates.csv uv_mask.csv.gz uv_coverage.csv power.csv sensitivity.csv gaps.csv'.split()
def validate():
    paths=raw(ROOT/'uv_manifest.json')['files']
    for name,key in paths.items():
        path=Path(name)
        if not path.resolve().is_relative_to(ROOT)or dig(path)!=key:raise ValueError('release '+name)
    c=allow_D(DISC);d=audit_D(DISC)
    if sum(len(z)for z in d.values())!=187:raise ValueError('scope')
    if any(t['bank']not in DROW for t in c)or len(set((t['bank'],t['recno'])for t in c))!=187:raise ValueError('key')
    if any(any('RV'in k for k in a)for i in IDS for a in read(UET/(i+'.csv'))):raise ValueError('UVES value')
    print('PASS all lock and release hashes. 187 historical discovery records, 486 UVES dates, no UVES velocity projection.',flush=True)
    return paths
def same(f,g):
    if dig(f)==dig(g):return
    a,b=read(f),read(g)
    if len(a)!=len(b):raise ValueError('row count '+str(f))
    exact=set('id host key output index night phase_group era star recno use reserve source reason eligibility eligible bank n instrument label legacy test_proposal alias_class'.split())
    for i,(x,y)in enumerate(zip(a,b)):
        if set(x)!=set(y):raise ValueError('fields '+str(f))
        for k,v in x.items():
            if v==y[k]:continue
            if k in exact:raise ValueError((f.name,i,k,v,y[k]))
            try:r,s=float(v),float(y[k])
            except ValueError:raise ValueError((f.name,i,k,v,y[k]))
            if not np.isclose(r,s,rtol=1.e-6,atol=1.e-6,equal_nan=True):raise ValueError((f.name,i,k,v,y[k]))
def repeat(files):
    dates=[UV/f for f in DATES]
    out=sorted((UV/'results').glob('*.csv.gz'))
    removed=set(dates+out+[REG])
    with tempfile.TemporaryDirectory(dir=ROOT,prefix='.uv-local-')as target:
        tmp=Path(target)
        for name in files:
            p=Path(name)
            if p in removed:continue
            f=tmp/p;f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,f)
        env=dict(os.environ,TMPDIR=str(tmp),XDG_CACHE_HOME=str(tmp),MPLCONFIGDIR=str(tmp),PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
        env.pop('HIST',None);env.pop('PYTHONPATH',None)
        for cli,products in [(['uv_masks.py'],dates),(['uv_results.py',DISC],out)]:
            if cli[0]=='uv_results.py':shutil.copyfile(REG,tmp/REG)
            subprocess.run([sys.executable,'-B',*cli],cwd=tmp,env=env,check=True,stdout=subprocess.DEVNULL)
            for f in products:
                same(f,tmp/f)
                if dig(f)!=dig(tmp/f):shutil.copyfile(f,tmp/f)
            print('PASS',cli[0],len(products),'tables',flush=True)
        if {q.name for q in (tmp/UV/'results').glob('*.csv.gz')}!={q.name for q in out}:raise ValueError('unexpected result')
    print('PASS',len(out)+len(dates),'tables replayed offline. No network access.',flush=True)
def main():
    os.chdir(ROOT)
    cli=argparse.ArgumentParser();cli.add_argument('--local',action='store_true');opts=cli.parse_args()
    p=validate()
    if opts.local:repeat(p)
if __name__=='__main__':main()
