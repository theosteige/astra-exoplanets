"""Assemble an offline release including the two immutable allocations."""
from co_replay import *
def package():
    lock=C/'allocation.json';paths={Path(k)for k in raw(lock)['files']}
    paths.add(lock);paths.update(Path('.').glob('co_*.py'))
    paths.update(Path(k)for k in 'nv_meta.py tt_reports.py tt_public.py tt_rank.py tt_roster.py pfs/hosts.csv kpf/hosts.csv'.split())
    paths.update(p for p in C.rglob('*')if p.is_file()and p.suffix in ('.csv','.json','.gz','.jsonl'))
    if Path('CO.md').is_file():paths.add(Path('CO.md'))
    if (C/'replay.log').exists()and (C/'replay.log').read_text().endswith('tables. Historical measurements only.\n'):paths.add(C/'replay.log')
    root=ROOT/'co_release'
    for p in sorted(paths):
        if not p.resolve().is_relative_to(ROOT):raise ValueError(p)
        d=root/p;d.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,d)
    m=root/'co_manifest.json'
    jwrite(m,dict(files={str(p):dig(p)for p in sorted(paths)},purpose='Five-star discovery comparison from historical RVBank and CLS. ESO and CORALIE metadata only. No candidate qualified for independent exposure.'))
    print(m.name,dig(m),len(paths),sum(p.stat().st_size for p in paths))
if __name__=='__main__':package()
