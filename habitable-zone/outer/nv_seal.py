from nv_meta import *
def make():
    p=D/'time_lock.json'
    if p.is_file():raise FileExistsError
    files=set(Path('.').glob('nv_*.py'))
    files.update(Path(x)for x in ['NV_TIME.md','tt_public.py','tt_roster.py','tt_rank.py','tt_reports.py'])
    for base in (D,D/'more'):
        files.update(x for x in base.iterdir()if x.is_file()and x.suffix in ['.csv','.gz','.json','.jsonl'])
    obj=dict(utc=now(),purpose='Metadata stage only, VizieR record number, BJD or JD and instrument labels. No velocity fields.',files={str(f):dig(f)for f in sorted(files)})
    jwrite(p,obj);code=dig(p);rows=allowed(code)
    print(code,len(files),'dependencies',sum(f.stat().st_size for f in files),len(rows),'tables')
if __name__=='__main__':make()
