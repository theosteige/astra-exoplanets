"""Curated portable local replay from static data and compressed authorized header projections."""
from sp_replay import *
def sources():
    paths={Path(x)for x in raw(STORE)['files']};paths.add(STORE)
    paths.update(Path('.').glob('sp_*.py'));paths.update({Path('co_model.py'),Path('co_data.py')})
    paths.update(p for p in SP.rglob('*')if p.is_file()and p.suffix in ('.json','.gz','.csv'))
    return paths
def package():
    rows,idx=load();audit(rows,idx)
    data=(OUT3/'headers.jsonl').read_bytes()
    if sha(data)!=raw(OUT3/'receipt.json')['sha256']:raise ValueError('input')
    (SP/'headers.jsonl.gz').write_bytes(gzip.compress(data,mtime=0))
    paths=sources()
    if Path('SP.md').is_file():paths.add(Path('SP.md'))
    if (SP/'replay.log').is_file()and (SP/'replay.log').read_text().endswith('No network access.\n'):paths.add(SP/'replay.log')
    root=ROOT/'sp_release'
    for p in sorted(paths):
        if not p.resolve().is_relative_to(ROOT):raise ValueError(p)
        d=root/p;d.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,d)
    m=root/'sp_manifest.json'
    jwrite(m,dict(files={str(p):dig(p)for p in sorted(paths)},purpose='CADC SPIRou archive. Five science directions and two controls. Only D headers were retrieved. No independent test measurements.'))
    print(m.name,dig(m),len(paths),sum(p.stat().st_size for p in paths))
if __name__=='__main__':package()
