"""Seal public metadata selectors and the static inventory before any target-level timestamps."""
from nr_time import *
def run():
    if NT.exists():raise FileExistsError
    files={Path(n)for n in raw(SP/'time_lock.json')['files']if n.endswith('.py')}
    files.update(Path('.').glob('nr_*.py'));files.update(q for q in N.rglob('*')if q.is_file())
    files.update(Path(k)for k in ('sp_names.py','sp_time.py','NR_TIME.md','spirou/guard.csv','spirou/sequence.csv','spirou/gcns.json','spirou/public/dr4.csv.gz','spirou/allocation.csv.gz','spirou/epochs/previous.csv.gz','coralie/dates/previous_ids.csv.gz','coralie/dates/past.json'))
    req=selectors()
    jwrite(NT,dict(utc=now(),requests=req,prior=BANKS,files={str(q):dig(q)for q in sorted(files)},role='Public identity, duration, time, location, product name and wavelength metadata only. Exactly 868 non-truncated ESO records plus 275 SPIRou Gl83.1 identities and earlier guard projections. No individual science values, headers or files.'))
    print(dig(NT),len(files),len(allowed(dig(NT))),sum(q.stat().st_size for q in files))
if __name__=='__main__':run()
