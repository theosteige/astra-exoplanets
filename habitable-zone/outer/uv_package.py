"""Stage the frozen UVES timing and RVBank/CLS discovery replay without outside products."""
from uv_replay import *
def make():
    paths={Path(k)for k in raw(REG)['files']}|{REG,Path('uv_package.py'),Path('uv_replay.py')}
    paths.update(f for f in UV.rglob('*')if f.is_file() and f.suffix in {'.csv','.gz','.json'})
    if Path('UV.md').is_file():paths.add(Path('UV.md'))
    if (UV/'replay.log').exists()and (UV/'replay.log').read_text().endswith('No network access.\n'):paths.add(UV/'replay.log')
    if not (UV/'results/decisions.csv.gz').is_file():raise ValueError('results pending')
    audit_D(DISC)
    root=ROOT/'uv_release'
    for p in sorted(paths):
        if not p.resolve().is_relative_to(ROOT)or p.is_symlink():raise ValueError(p)
        f=root/p;f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,f)
    m=root/'uv_manifest.json'
    jwrite(m,dict(files={str(p):dig(p)for p in sorted(paths)},purpose='Butler UVES timing audit, legacy discovery projections and fixed three-star test. No UVES measurements.'))
    print(m.name,dig(m),len(paths),sum(f.stat().st_size for f in paths))
if __name__=='__main__':make()
