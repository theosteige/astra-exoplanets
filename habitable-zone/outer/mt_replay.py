"""Reproduce the TESS-first experiment from the immutable metadata selection.
The raw inputs, temporary libraries and products remain inside the replay stage.
"""
from me_replay import HERE,copy_local,compare,compare_rows,csv_body,digest,restore
from pathlib import Path
import argparse,tempfile,shutil,io,os,sys,csv,json,hashlib,gzip
MT=Path('mt');AL=MT/'assignment.json';TS=MT/'forecast_lock.json'
A='58d496756da17767c85e96282f55b0b54c59a9a4eab7e01ee32f8af3844febf5'
B='923787d30cc44a6a38ea3dcf7d69ac2d9c976067a85fc3412650fc57b83b7d77'
def files():
    out={str(AL):A,str(TS):B}
    for f,s in [(AL,A),(TS,B)]:
        if digest(HERE/f)!=s:raise ValueError(f)
        out.update(json.loads((HERE/f).read_bytes())['files'])
    for n,d in out.items():
        if not(HERE/n).resolve().is_relative_to(HERE)or digest(HERE/n)!=d:raise ValueError(n)
    return out
def discover(local):
    import mt_fetch,mt_search,mt_alias,mt_shape,mt_ephem,mt_trial
    copy_local(local,MT/'input')
    mt_fetch.run(A);f=MT/'sources.csv.gz';compare(f,('first','received','url','extracted_sha256'));restore(f)
    mt_search.run();mt_alias.run();mt_shape.run();mt_ephem.run()
    ctr,_,_=mt_trial.known();mt_fetch.dump('discovery_calibration.csv',ctr)
    for filename,size in json.loads((HERE/MT/'discovery_tables.json').read_bytes()).items():
        dt=csv_body(MT/filename)
        if hashlib.sha256(dt).hexdigest()!=size['csv_sha256']:raise ValueError(('complete exploratory CSV digest',filename))
        print('reproduced full ledger',filename,size['rows'],flush=True)
    for name in ['summary.csv','stats.csv.gz','alias_stats.csv','shapes.csv.gz','selection.csv.gz','forecast.csv','epochs.csv.gz','planned.csv','discovery_calibration.csv']:
        path=MT/name;compare(path);restore(path)
def test(local):
    import mt_hold,mt_trial,numpy as np
    copy_local(local,MT/'held')
    if not(MT/'input').exists():copy_local(local,MT/'input')
    if not(MT/'input').exists():
        import mt_fetch
        _,rows=mt_fetch.verify(A)
        for r in rows:
            if r['role']=='calibration':mt_fetch.acquire(r)
    mt_hold.run(B);q=MT/'test'
    tab=lambda f:list(csv.DictReader(io.StringIO(csv_body(f).decode())))
    receipt=q/'receipt.csv.gz'
    prev=tab(HERE/receipt);run=tab(receipt)
    if len(prev)!=len(run):raise ValueError('changed holdout coverage')
    for old,new in zip(prev,run):
        skip=['url','first','received','transfer_hash','transfer_bytes']
        if old['mode']=='tesscut':
            # TESSCut regenerates its ZIP and FITS date cards. Require the
            # exact extracted flux and BJD TDB array digests even on a new ZIP.
            skip+=['archive_sha256','nbyte']
        else:skip+=['extracted_sha256']
        compare_rows([old],[new],ignore=skip)
    compare(q/'missing.csv',('reason',))
    mt_trial.test(B)
    for n in ['outcomes.csv','events.csv.gz','masks.csv','calibration.csv','earlier.csv']:compare(q/n)
    vec=lambda p:np.frombuffer(gzip.decompress(p.read_bytes()),dtype='<f8')
    for n in ['within.f8.gz','combined.f8.gz']:
        np.testing.assert_allclose(vec(HERE/q/n),vec(q/n),rtol=1.e-8,atol=1.e-7)
        print('rotation check',n,len(vec(q/n)),flush=True)
    import mt_edge
    (MT/'posthoc').mkdir(exist_ok=True)
    mt_edge.run()
    for n in ['gaps.csv','one_sided.csv']:compare(MT/'posthoc'/n)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--local',type=Path,help='parent directory containing mt/input and mt/held')
    p.add_argument('--part',choices=['all','audit','discovery','test'],default='all')
    a=p.parse_args();local=a.local.resolve()if a.local else None
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',NUMBA_NUM_THREADS='1')
    if not __debug__:raise ValueError('enable assertions')
    d=files();old=Path.cwd()
    with tempfile.TemporaryDirectory(dir=HERE,prefix='.mt-replay-')as root:
        try:
            os.chdir(root);tempfile.tempdir=root
            os.environ.update(TMPDIR=root,XDG_CACHE_HOME=root,MPLCONFIGDIR=root,CLANG_MODULE_CACHE_PATH=root)
            for n in d:
                f=Path(n);f.parent.mkdir(exist_ok=True,parents=True);restore(f)
            from mt_hold import validate
            validate(B)
            if a.part in ['all','discovery']:discover(local)
            validate(B)
            if a.part in ['all','test']:test(local)
            print('verified TESS-first',a.part,B,len(d),'registered files',flush=True)
        finally:os.chdir(old)
if __name__=='__main__':main()
