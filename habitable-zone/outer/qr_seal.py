from qr_times import *
def run():
    p=Q/'time_lock.json'
    if p.is_file():raise FileExistsError
    files=set(Path('.').glob('qr_*.py'));files.update({Path('QR_TIME.md'),D/'parts.csv',D/'viz.jsonl'})
    files.update(Path(x)for x in ['nv_base.py','nv_meta.py','nv_guard.py','nv_viz.py','nv_schema.py','nv_disjoint.py','nv_roster.py'])
    files.update(x for x in Q.iterdir()if x.is_file()and x.suffix in ('.csv','.json','.jsonl','.gz'))
    jwrite(p,dict(utc=now(),files={str(f):dig(f)for f in sorted(files)},scope='Only projected record identifiers, Julian dates and instrument names. No velocities.'))
    code=dig(p);rows=authorized(code);print(code,len(files),'dependencies',sum(f.stat().st_size for f in files),len(rows),'tables')
if __name__=='__main__':run()
