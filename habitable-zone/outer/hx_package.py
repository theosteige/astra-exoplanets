"""Transfer the time index, signed D-only records and deterministic replay into a small release."""
from hx_replay import *
def build_release():
    stage(True)
    if not (HXR/'result/gates.csv').exists():raise ValueError('missing outcome')
    keep={Path(k)for k in raw(LOCK)['files']}|{LOCK}
    keep.update(Path('.').glob('hx_*.py'))
    keep.update(f for f in HXR.rglob('*')if 'review'not in f.parts and f.is_file()and f.suffix in ('.gz','.csv','.json'))
    if Path('HX.md').is_file():keep.add(Path('HX.md'))
    if (HXR/'replay.log').is_file()and (HXR/'replay.log').read_text().endswith('No network access.\n'):keep.add(HXR/'replay.log')
    release=ROOT/'hx_release';sums={}
    for f in sorted(keep):
        if f.is_symlink()or not f.resolve().is_relative_to(ROOT):raise ValueError('scope '+str(f))
        g=release/f;g.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,g);sums[str(f)]=dig(g)
        if sums[str(f)]!=dig(f):raise ValueError('installation')
    meta=release/'hx_manifest.json'
    jwrite(meta,dict(role='Two-host archival RV discovery. Additional evidence and clocks would require separate verification. No test velocities here.',time_lock=TIME_SHA,allocation=DS,clearance=dig(HXR/'D/clearance.json'),files=sums))
    print(meta.name,dig(meta),len(sums),sum(p.stat().st_size for p in keep))
if __name__=='__main__':build_release()
