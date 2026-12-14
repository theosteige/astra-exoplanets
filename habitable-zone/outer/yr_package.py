"""Assemble a portable discovery-level archive with all selections and failures retained."""
from yr_run import *
import shutil
BUNDLE=Path('yr_release')
DIGEST='d3ee08f219b5fdb564990397ac100862c1ec1bfaa26ec5edf861e13b4ee5232b'
DATA='ee6a6d7a42d67613766d0b1fd63a8c6566379a6c97521065f1ff38bc62ff691e'
def package():
    p,a=allowed(DIGEST,DATA)
    inputs={ALLOC,RELEASE,Path('YR_RESULTS.md'),Path('yr_package.py'),Path('yr_replay.py')}
    for src in (ALLOC,RELEASE):
        for k,h in json.loads(src.read_bytes())['files'].items():
            f=Path(k)
            if dig(f)!=h:raise ValueError('dependency changed '+str(f))
            inputs.add(f)
    obs=raw(p,a,DIGEST,DATA)
    if sum(len(x)for x in obs.values())!=936:raise ValueError('data count')
    inputs.update(x for folder in [OBS,OUT]for x in folder.iterdir()if x.is_file()and x.suffix in ('.csv','.gz','.json'))
    if len(read(OUT/'screen.csv'))!=3:raise ValueError('summary')
    for f in sorted(inputs):
        dst=BUNDLE/f
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or not dst.resolve().is_relative_to(BUNDLE.resolve()):raise ValueError('path')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b or (b'/min'+b'oc/'in b and f.suffix!='.py'):raise ValueError('redaction '+str(f))
        dst.parent.mkdir(parents=True,exist_ok=True)
        if dst.exists()and dig(dst)!=dig(f):raise ValueError('conflicting package')
        if not dst.exists():shutil.copyfile(f,dst)
    h={str(f):dig(BUNDLE/f)for f in sorted(inputs)}
    root=BUNDLE/'yr_manifest.json'
    jwrite(root,dict(files=h,dates=[CODE,HC,PP],discovery=DATA,allocation=DIGEST,scope='Three pre-selected discovery combinations, their earlier control and prior-art receipts. No held-out science measurements.'))
    print('PASS',len(h),sum(f.stat().st_size for f in inputs),dig(root))
if __name__=='__main__':package()
