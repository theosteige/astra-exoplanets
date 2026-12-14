"""Assemble a relocatable release without the other star or any q05 reserve observations."""
from qa_fetch import *
import shutil
def package():
    auth=dig(AL)
    a,b,c,reg=opened(auth)
    release=Path('qa_release')
    files={Path(z)for z in json.loads(AL.read_bytes())['files']}
    files.add(AL)
    files.update(Path('.').glob('qa_*.py'))
    files.update(f for f in D.iterdir()if f.is_file()and not f.name.startswith('.'))
    files.update((QA/'results').glob('*.csv'))
    files.update((QA/'diagnostic').glob('*.csv'))
    for f in [Path('QA_RESULTS.md'),QA/'replay.log']:
        if f.exists():files.add(f)
    for f in sorted(files):
        d=release/f
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or not d.resolve().is_relative_to(release.resolve()):raise ValueError('path')
        if f.suffix!='.gz'and b'/Us'+b'ers/'in f.read_bytes():raise ValueError('path '+str(f))
        d.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,d)
    items={str(f):dig(release/f)for f in sorted(files)}
    dest=release/'qa_manifest.json'
    jwrite(dest,dict(files=items,timing=AUTH,discovery=auth,scope='Gl 725 A only. No reserve velocities, no component B velocities.'))
    print('manifest',dig(dest),len(files),sum(f.stat().st_size for f in files))
if __name__=='__main__':package()
