"""Package static and identity-only evidence under a relative directory."""
from hw_schedule import *
import shutil
def save():
    out=Path('hw_release')
    m=verify(FROZEN);checked()
    files={Path(k)for k in m['files']}|{LOCK,HW/'history_extra.json',Path('HW_RESULTS.md')}
    files.update(f for root in [OUT,DATES]for f in root.iterdir()if f.is_file()and f.suffix in ('.csv','.gz','.json'))
    files.update(Path(p)for p in ['hw_counter.py','hw_power.py','hw_schedule.py','hw_replay.py','hw_package.py'])
    for p in sorted(files):
        f=out/p
        if not p.is_file()or p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or not f.resolve().is_relative_to(out.resolve()):raise ValueError('scope '+str(p))
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('path '+str(p))
        f.parent.mkdir(exist_ok=True,parents=True)
        if f.exists()and dig(f)!=dig(p):raise ValueError('changed '+str(f))
        if not f.exists():shutil.copyfile(p,f)
    manifest=out/'hw_manifest.json'
    jwrite(manifest,dict(time=FROZEN,scope='No science. HWO calendar audit, static HD 166620 comparison.',files={str(p):dig(out/p)for p in sorted(files)}))
    print('PASS',len(files),sum(p.stat().st_size for p in files),dig(manifest))
if __name__=='__main__':save()
