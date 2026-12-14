from co_time import *
def lock():
    f=C/'time_lock.json';assert not f.exists()
    files={Path(n)for n in json.loads(Path('kpf/time_lock.json').read_bytes())['files']if n.endswith('.py')}
    files.update(Path('.').glob('co_*.py'))
    files.update(map(Path,'CO_TIME.md tt_rank.py tt_public.py tt_reports.py tt_roster.py nv_meta.py'.split()))
    files.update(x for x in C.glob('*')if x.is_file()and x.suffix in ('.gz','.json','.csv'))
    files.update((C/'public').glob('*'));files.update((C/'tic').glob('*.json'))
    for i in [0,8,104,120]:
        for ext in ('csv','json'):files.add(C/'small'/(str(i)+'.'+ext))
    rows=current_ids()
    if sum(x['expected']for x in rows)!=13551:raise ValueError('catalogue drift')
    jwrite(f,dict(utc=now(),prior=OLD,requests=rows,role='Time/index/instrument/publicity and pointing only. Project legacy HARPS, RVBank and CLS time and identity columns listed here for the five selected directions. Permit earlier ESO ID comparison from file names and dp_id key only. No RV, uncertainty, spectrum, CCF, stellar activity or data header. No science product downloads, no other targets.',files={str(p):dig(p)for p in sorted(files)}))
    print(dig(f),len(files),len(allowed(dig(f))),sum(p.stat().st_size for p in files))
if __name__=='__main__':lock()
