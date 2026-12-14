from nv_fetch import *
def run():
    p=D/'allocation.json'
    if p.is_file():raise FileExistsError
    old=D/'time_lock.json'
    assert dig(old)==LOCK
    files={Path(n)for n in json.loads(old.read_bytes())['files']}
    files.add(old);files.update(Path('.').glob('nv_*.py'));files.add(Path('NV_PLAN.md'))
    files.update(x for x in D.iterdir()if x.is_file()and x.suffix in ('.csv','.json','.gz'))
    files.update(x for x in (D/'time').iterdir()if x.suffix in ('.csv','.json'))
    a=read(D/'parts.csv')
    roles=dict(Counter(r['role']for r in a))
    assert roles==dict(discovery=306,reserve=184,exclude=21)
    obj=dict(utc=now(),role='VizieR discovery-only, four northern targets. No other velocity observations authorized.',roles=roles,files={str(f):dig(f)for f in sorted(files)})
    jwrite(p,obj);code=dig(p);roster=registered(code)
    print(code,len(files),'files',sum(f.stat().st_size for f in files),len(roster),'hosts')
if __name__=='__main__':run()
