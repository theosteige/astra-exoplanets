"""Make an offline replay bundle for the assigned external validation attempt."""
from wx_replay import *
from wx_confirm import confirm
def make():
    confirm();replay(FC,'science')
    files={Path(k)for k in raw(FZ)['files']}|{FZ}
    files.update(Path('.').glob('wx_*.py'))
    files.update(x for x in W.rglob('*')if x.is_file()and x.suffix in ('.csv','.json','.gz'))
    if (W/'replay.log').exists()and (W/'replay.log').read_text().endswith('No network access.\n'):files.add(W/'replay.log')
    if Path('WX.md').exists():files.add(Path('WX.md'))
    root=ROOT/'wx_release'
    if not (W/'results/tests.csv.gz').exists():raise FileNotFoundError
    for f in sorted(files):
        if not f.resolve().is_relative_to(ROOT)or f.is_symlink():raise ValueError(f)
        p=root/f;p.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(f,p)
    target=root/'wx_manifest.json'
    jwrite(target,dict(files={str(p):dig(p)for p in sorted(files)},purpose='Separate prospective follow-up of two subthreshold clocks at Wolf 918, one GJ 433 b calibration, retained formal discovery null, no external data outside registered selectors.'))
    print(target.name,dig(target),len(files),sum(p.stat().st_size for p in files))
if __name__=='__main__':make()
