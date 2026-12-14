from qr_fetch import *
def run():
    p=Q/'allocation.json'
    if p.is_file():raise FileExistsError
    authorized(CODE)
    old=Q/'time_lock.json'
    files={Path(k)for k in json.loads(old.read_bytes())['files']}
    files.update((old,Path('QR_PLAN.md'),Path('tt_public.py'),Path('tt_reports.py')))
    files.update(Path('.').glob('qr_*.py'))
    files.update(f for f in Q.rglob('*') if f.is_file()and f.suffix in ('.json','.csv','.gz','.jsonl'))
    assert not(Q/'discovery').exists()
    a=read(Q/'parts.csv');roles=dict(Counter(x['role']for x in a))
    assert roles==dict(discovery=210,reserve=124,exclude=2031)
    obj=dict(utc=now(),role='Three specified discovery-only public VizieR RV subsets. All unlisted and reserved velocity rows remain closed.',roles=roles,files={str(f):dig(f)for f in sorted(files)})
    jwrite(p,obj);code=dig(p);z=registered(code)
    print(code,len(files),sum(f.stat().st_size for f in files),len(z))
if __name__=='__main__':run()
