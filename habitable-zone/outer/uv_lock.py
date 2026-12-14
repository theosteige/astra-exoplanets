"""Seal the seven-star index and static prior audit before any individual-date request."""
from uv_time import *
def run():
    if UT.exists()or UET.exists():raise FileExistsError
    files={Path(k)for k in raw(Path('nirps/time_lock.json'))['files']if k.endswith('.py')}
    files.update(Path('.').glob('uv_*.py'))
    files.update(f for f in UV.rglob('*')if f.is_file())
    files.update(Path(k)for k in ['UV_TIME.md','nv_schema.py','spirou/sequence.csv','spirou/gcns.json','nirps/time_lock.json'])
    d=dict(utc=now(),role='Only projected timestamps, identifiers, positions, exposure durations, instrument names and earlier split boundaries. All UVES and legacy velocity or error columns strictly closed.',targets=scope(),files={str(f):dig(f)for f in sorted(files)})
    jwrite(UT,d)
    print(dig(UT),len(files),len(allow(dig(UT))['requests']),sum(f.stat().st_size for f in files))
if __name__=='__main__':run()
