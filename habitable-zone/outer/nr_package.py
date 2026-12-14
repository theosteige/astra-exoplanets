"""Stage an offline ESO discovery projection without ancillary spectra or new network calls."""
from nr_replay import *
def sources():
    paths={Path(x)for x in raw(ALLOC)['files']};paths.add(ALLOC)
    paths.update(Path('.').glob('nr_*.py'))
    paths.update(Path(v+'.py')for v in 'co_model co_data sp_reduce sp_model sp_scan sp_storage sp_canonical sp_fetch sp_split'.split())
    paths.update(p for p in N.rglob('*')if p.is_file()and p.suffix in ('.json','.gz','.csv'))
    return paths
def package():
    rows,idx=load();audit(rows,idx)
    data=(DEST/'headers.jsonl').read_bytes()
    if sha(data)!=raw(DEST/'receipt.json')['sha256']:raise ValueError('input')
    (N/'headers.jsonl.gz').write_bytes(gzip.compress(data,mtime=0))
    paths=sources()
    if Path('NR.md').is_file():paths.add(Path('NR.md'))
    if (N/'replay.log').is_file()and (N/'replay.log').read_text().endswith('No network access.\n'):paths.add(N/'replay.log')
    root=ROOT/'nr_release'
    for p in sorted(paths):
        if not p.resolve().is_relative_to(ROOT)or p.is_symlink():raise ValueError(p)
        d=root/p;d.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,d)
    m=root/'nr_manifest.json'
    jwrite(m,dict(files={str(p):dig(p)for p in sorted(paths)},purpose='Public NIRPS and HARPS headers. Three science targets and two controls. Only sealed discovery headers requested. No independent test measurements.'))
    print(m.name,dig(m),len(paths),sum(p.stat().st_size for p in paths))
if __name__=='__main__':package()
