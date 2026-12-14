"""Execute D-only GJ 649 without any further queries or shared-star observations."""
from gg_screen import *
def name(k):
    return k+('.csv.gz'if k in ('nightly','nulls','aliases','transfer','rivals','activity','season','stress')else'.csv')
def analyze(code,release):
    data=load(code,release);store,logs,quality=reduce(data);out=screen(store)
    out['nightly']=logs;out['quality']=quality
    if len(out['nulls'])!=6*NREP or len(out['peaks'])!=24 or len(out['planet_b'])!=10:raise ValueError('scope')
    return out
def offline(e,args):
    if e in ('socket.connect','socket.bind','socket.sendto','socket.sendmsg','socket.getaddrinfo'):raise RuntimeError('offline')
def run(code,release):
    if RESULT.exists():raise ValueError('previous run')
    rows=analyze(code,release);RESULT.mkdir()
    for k,v in rows.items():
        if v:write(RESULT/name(k),v)
    for r in rows['verdict']:print(r['track'],r['rank'],r['P'],r['Q'],r['m'],r['p_adjusted'],r['failure'])
    print('PASS',len(rows),len(rows['verdict']),sum(x['pass_all']for x in rows['verdict']))
if __name__=='__main__':sys.addaudithook(offline);run(*sys.argv[1:])
