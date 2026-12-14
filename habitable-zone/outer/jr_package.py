"""Create portable discovery-only release, including the two earlier authorizations."""
from jr_search import *
import shutil
def save_bundle(first,second):
    v=valid(first,second)
    if v['discovery']!=166 or len(load_disc(first,second).t)!=57:raise ValueError('bad discovery')
    out=Path('jr_release');manifest=out/'jr_manifest.json'
    if manifest.exists():raise ValueError('locked')
    files={Path(k)for f in [ALLOC,CONFIRM]for k in json.loads(f.read_bytes())['files']}|{ALLOC,CONFIRM,Path('JR_RESULTS.md'),Path('jr_replay.py'),Path('jr_package.py')}
    for part in (OBS,RESULT):files.update(f for f in part.iterdir()if f.is_file()and f.suffix in ['.csv','.gz','.json'])
    for src in sorted(files):
        f=out/src
        if not src.is_file()or src.is_symlink()or not src.resolve().is_relative_to(Path.cwd())or not f.resolve().is_relative_to(out.resolve()):raise ValueError('file')
        b=gzip.decompress(src.read_bytes())if src.suffix=='.gz'else src.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('path '+str(src))
        f.parent.mkdir(exist_ok=True,parents=True)
        if f.exists()and dig(f)!=dig(src):raise ValueError('changed file '+str(src))
        if not f.exists():shutil.copyfile(src,f)
    jwrite(manifest,dict(time=CODE,allocation=first,release=second,scope='GJ 4274 internal discovery analysis. Retained reserve identifiers only. No reserve data or planet inference.',files={str(f):dig(out/f)for f in sorted(files)}))
    print('BUNDLE',len(files),sum(f.stat().st_size for f in files),dig(manifest))
if __name__=='__main__':save_bundle(*sys.argv[1:])
