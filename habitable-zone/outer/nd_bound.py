"""Bind the initial allocation, both analysis tracks, and the subsequent preflight receipts."""
from nd_window import *
from nd_run import name
import nd_confirm,nd_trial,contextlib
DRAFT='2cdfef71ea3f2a8b21289e478cd2f3bee58c21436e2b792cf9a8cf7c01b7a7c3'
WINDOW=ND/'window_lock.json'
def bind():
    if WINDOW.exists()or RELEASE.exists()or OBS.exists()or PRE.exists():raise ValueError('registered')
    q=approved(DRAFT);m=check(ALLOC,DRAFT)
    files={Path(k)for k in m['files']}
    files.update([ALLOC,Path('nd_bound.py'),Path('nd_window.py'),Path('nd_trial.py'),Path('ND_WINDOW.md'),PLAN/'rehearsal.csv',PLAN/'window_coverage.csv.gz'])
    if len(read(PLAN/'window_coverage.csv.gz'))!=640:raise ValueError('synthetic')
    for p in files:
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('file')
        if p.suffix!='.gz'and b'/Us'+b'ers/'in p.read_bytes():raise ValueError('personal')
    jwrite(WINDOW,dict(utc=now(),initial=DRAFT,scope='Two discovery tracks with eightfold correction, earlier controls unchanged. Metadata preflight only before second release.',family=TOTAL,files={str(p):dig(p)for p in sorted(files)}))
    print('PASS',dig(WINDOW),len(files),sum(x.stat().st_size for x in files))
def auth(key,second=None):
    m=check(WINDOW,key)
    if m['initial']!=DRAFT or m['family']!=8 or TOTAL!=8:raise ValueError('allocation')
    q=approved(DRAFT)
    if second:
        v=check(RELEASE,second)
        if v['window']!=key or v['allocation']!=DRAFT or v['probe']!=proof(q,DRAFT):raise ValueError('preflight')
    return q
def confirm(key):
    if RELEASE.exists()or OBS.exists():raise ValueError('closed')
    q=auth(key);proofs=proof(q,DRAFT)
    deps=[ALLOC,WINDOW,Path('nd_bound.py'),Path('nd_release.py')]
    for s in q['queries']:
        deps+=[PRE/(s['key']+k)for k in ['.csv.gz','.json']]
    jwrite(RELEASE,dict(utc=now(),window=key,allocation=DRAFT,probe=proofs,files={str(p):dig(p)for p in sorted(deps)}))
    print('PASS',len(deps),dig(RELEASE))
def dual(key,second):
    auth(key,second);data=raw(DRAFT,second);samples,stats,nightly=reduced(data)
    print('D',[(x['star'],x['inst'],x['nights'],x['failures'])for x in stats if x['mode']=='primary'],flush=True)
    # Print only the final eightfold probabilities.
    with contextlib.redirect_stdout(io.StringIO()):base=scan(samples)
    output=pressure(base,samples);output['nightly']=nightly;output['quality']=stats
    for k in ['screen','window_screen']:
        for r in output[k]:print(k,r,flush=True)
    return output
def filename(k):
    if k in ['window_leaveout','window_aliases','rivals']:return OUT/(k+'.csv.gz')
    return name(k)
def run(argv):
    cmd=argv[0]
    if cmd=='bind':return bind()
    key=argv[1];second=argv[2]if len(argv)>2 else None
    q=auth(key,second)
    if cmd=='verify':
        print('PASS',len(q['queries']),sum(len(z['ids'])for z in q['queries']),sum(map(len,q['DR1']['dates'].values())),len(q['protected']),TOTAL)
    elif cmd=='preflight'and not second:
        if RELEASE.exists()or OBS.exists():raise ValueError('preflight closed')
        for s in q['queries']:tap(s,DRAFT)
    elif cmd=='seal'and not second:confirm(key)
    elif cmd=='release'and second:main(['release',DRAFT,second])
    elif cmd=='score'and second:
        results=dual(key,second);OUT.mkdir(exist_ok=True)
        for k,rows in results.items():
            if not rows:continue
            path=filename(k)
            if path.exists():
                if read(path)!=[{a:str(v)for a,v in x.items()}for x in rows]:raise ValueError('replay '+k)
            else:write(path,rows)
        print('PASS',sum(bool(x)for x in results.values()),len(results['controls']),sum(v['pass_all']for k in ['screen','window_screen']for v in results[k]))
    else:raise ValueError('mode')
if __name__=='__main__':run(sys.argv[1:])
