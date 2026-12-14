"""Lock a diagnostic after a failed primary reduction. Never acquire new exposures."""
from nd_adjust import *
def signed_example():
    checks=[]
    for sign in [1,-1]:
        x=nd_trial.sample_sign(1)
        for k in [LA,NE]:
            for a in x[k,'primary']:
                t=a.t
                a.y=-1.381*np.sin((t-2456305.38)*2.*np.pi/12.9394)if k==LA else -3.22*np.sin((t-2459070.90)*2.*np.pi/15.04)-1.77*np.sin((t-2458956.3962)*2*np.pi/2.616235)
                a.y=sign*(a.y+.08*np.sin(t*2.173))
        q=tc_checks(x)
        if controlled(q)!=(sign==1):raise ValueError('mock sign')
        checks.extend(dict(sign=sign,**r)for r in q)
    return checks
def lock():
    if AMENDED.exists()or AD.exists():raise ValueError('closed')
    c=diagnostics();fake=signed_example();save('tc_mock.csv',fake)
    deps={WIN_PATH for WIN_PATH in [WINDOW,RELEASE,ALLOC,Path('nd_recheck.py'),Path('nd_adjust.py'),Path('ND_ADAPTER.md'),PLAN/'tc_mock.csv']}
    for f in [WINDOW,RELEASE]:
        deps.update(Path(k)for k in json.loads(f.read_bytes())['files'])
    deps.update(f for root in (OUT,OBS)for f in root.iterdir()if f.is_file())
    if len(read(OUT/'screen.csv'))!=2 or any(s['failed']!='missing data'for s in read(OUT/'screen.csv')):raise ValueError('primary')
    for f in deps:
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('scope')
        if f.suffix!='.gz'and b'/Us'+b'ers/'in f.read_bytes():raise ValueError('privacy')
    jwrite(AMENDED,dict(utc=now(),scope='After the failed discovery run, prior to alternate evaluation, no retrieval or reserve access.',release=DATA,window=WIN,quality=c,family=16,files={str(f):dig(f)for f in sorted(deps)}))
    print('PASS',len(deps),dig(AMENDED),sum(f.stat().st_size for f in deps))
if __name__=='__main__':lock()
