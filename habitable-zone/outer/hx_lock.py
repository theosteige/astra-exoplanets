"""Verify exact targeted metadata scope before retrieval."""
from hx_time import *
def run():
    if HXLOCK.exists()or DATES.exists():raise FileExistsError('sealed')
    files={Path(k)for k in raw(W/'forecast.json')['files']if k.endswith('.py')}
    files.update(Path('.').glob('hx_*.py'))
    files.update(p for p in HXR.rglob('*')if p.is_file())
    files.update(Path(k)for k in ('HX_TIME.md','pfs/overlap.csv','spirou/gcns.json','spirou/sequence.csv','wolf/hires_counts.csv.gz','wolf/hires_counts.json','wolf/hires25.json','wolf/form_table1.json','wolf/form_tablea1.json','wolf/forecast.json'))
    if any(not f.resolve().is_relative_to(Path.cwd())for f in files):raise ValueError('outside')
    d=dict(utc=now(),role='Two HIRES targets. Project timestamps, exposure durations, instrument labels, coordinates, identifiers and prior cutoff metadata only. No measurements or additional observations.',scope=arrangement(),files={str(f):dig(f)for f in sorted(files)})
    jwrite(HXLOCK,d);scope=permit(dig(HXLOCK))
    print(dig(HXLOCK),len(files),len(scope['requests']),sum(f.stat().st_size for f in files))
if __name__=='__main__':run()
