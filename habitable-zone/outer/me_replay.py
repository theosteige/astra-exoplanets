"""Run a complete MEarth-to-TESS trial in a private, disposable stage.
The frozen selection context and published prior metadata are inputs. Re-querying
targets can change the survey and is deliberately separate from reproduction.
All writes stay in a newly created directory below this script's own directory.
"""
from pathlib import Path
import os,sys,gzip,io,csv,json,hashlib,shutil,math,tempfile,argparse
HERE=Path(__file__).resolve().parent
FZ=Path('mearth/forecast_lock.json')
EXPECTED='2da8f1ba7164e1834aecb199c25e4e18036af04a03fbeba2879a1a86e55625ea'
M=Path('mearth')
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def csv_body(p):return gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
def code_and_files():
    if digest(HERE/FZ)!=EXPECTED:raise ValueError('forecast digest')
    seal=json.loads((HERE/FZ).read_bytes())
    for n,h in seal['files'].items():
        if not(HERE/n).resolve().is_relative_to(HERE)or digest(HERE/n)!=h:raise ValueError(n)
    return seal
def copy_local(local,where):
    if not local:return
    src=local/where
    if not src.is_dir():raise FileNotFoundError(src)
    for p in src.rglob('*'):
        if p.is_file()and not p.name.endswith('.part'):
            tgt=where/p.relative_to(src);tgt.parent.mkdir(exist_ok=True,parents=True)
            try:os.link(p,tgt)
            except OSError:shutil.copyfile(p,tgt)
def compare_rows(a,b,ignore=()):
    if len(a)!=len(b):raise ValueError(('row count',len(a),len(b)))
    for i,(x,y)in enumerate(zip(a,b)):
        if set(x)!=set(y):raise ValueError(('schema',set(x)^set(y)))
        for k,s in x.items():
            if k in ignore or s==y[k]:continue
            try:
                aa,bb=float(s),float(y[k])
                if math.isclose(aa,bb,rel_tol=0. if abs(aa)>1.e6 else 1.e-8,abs_tol=1.e-7):continue
            except (ValueError,TypeError):pass
            raise ValueError((i,k,str(s)[:80],str(y[k])[:80]))
def compare(f,ignore=()):
    a=csv_body(HERE/f);b=csv_body(f)
    if a!=b:
        tab=lambda x:list(csv.DictReader(io.StringIO(x.decode())))
        compare_rows(tab(a),tab(b),ignore)
    print('replayed',f,'exact'if a==b else'scientific values',flush=True)
def restore(f):shutil.copyfile(HERE/f,f)
def discover(local,seal):
    import me_fetch,me_data,me_score,me_search,me_stress,me_quality,me_inventory,me_refine
    copy_local(local,M/'input')
    me_fetch.run(seal['allocation']);p=M/'products.csv.gz'
    compare(p,('start','received','attempts'));restore(p)
    me_score.diagnostics()
    me_search.run();me_stress.run();me_quality.run()
    q=M/'derived'
    for n,item in json.loads((HERE/q/'exploratory.json').read_bytes()).items():
        b=csv_body(q/n)
        if hashlib.sha256(b).hexdigest()!=item['csv_sha256']:raise ValueError(('full exploratory output differs',n))
        print('replayed',n,'complete CSV digest',flush=True)
    me_fetch.write('derived/hypotheses.csv.gz',me_inventory.retain())
    me_refine.generate()
    for name in ('summary.csv','controls.csv','diagnostics.csv.gz','quality.csv.gz','visits.csv.gz','hypotheses.csv.gz','forecast.csv','epochs.csv.gz'):
        compare(q/name);restore(q/name)
def validate(local):
    import me_tess,me_experiment,numpy as np
    copy_local(local,M/'tess')
    me_tess.acquire(EXPECTED);q=M/'test'
    compare(q/'receipt.csv.gz',('first','received','url','extracted_sha256'))
    me_experiment.trial(EXPECTED)
    for f in ['events.csv.gz','outcomes.csv']:compare(q/f)
    vec=lambda p:np.frombuffer(gzip.decompress(p.read_bytes()),dtype='<f8')
    f=q/'family.f8.gz'
    np.testing.assert_allclose(vec(HERE/f),vec(f),rtol=1.e-8,atol=1.e-7)
    print('replayed family rotations',len(vec(f)),flush=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',type=Path,help='parent directory of a complete mearth/input and mearth/tess raw cache')
    parser.add_argument('--part',choices=['all','discovery','test','audit'],default='all')
    a=parser.parse_args();local=a.local.resolve()if a.local else None
    if not __debug__:raise RuntimeError('Python assertions required')
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',NUMBA_NUM_THREADS='1')
    seal=code_and_files();origin=Path.cwd()
    with tempfile.TemporaryDirectory(dir=HERE,prefix='.me-replay-')as tmp:
        try:
            root=Path(tmp);os.chdir(root)
            os.environ.update(TMPDIR=tmp,XDG_CACHE_HOME=tmp,MPLCONFIGDIR=tmp,CLANG_MODULE_CACHE_PATH=tmp)
            tempfile.tempdir=tmp
            for filename in list(seal['files'])+[str(FZ)]:
                f=Path(filename);f.parent.mkdir(exist_ok=True,parents=True);restore(f)
            from me_tess import verify
            from me_selftest import selftest
            verify(EXPECTED);selftest()
            if a.part in ('all','discovery'):discover(local,seal)
            verify(EXPECTED)
            if a.part in ('all','test'):validate(local)
            print('verified',a.part,'seal',EXPECTED,'dependencies',len(seal['files']),flush=True)
        finally:os.chdir(origin)
if __name__=='__main__':main()
