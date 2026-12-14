"""Offline guarded GP discovery execution."""
from gp_screen import *
def name(k):
    return k+('.csv.gz'if k in ('nightly','nulls','aliases','transfer','rivals','activity','season','stress')else'.csv')
def analyze(code):
    v=load(code);store,logs,quality=reduce(v);out=screen(store);out['nightly']=logs;out['quality']=quality
    if len(out['nulls'])!=6*NREP or len(out['peaks'])!=24 or len(out['giants'])!=20:raise ValueError('scope')
    return out
def offline(e,args):
    if e in ('socket.connect','socket.bind','socket.sendto','socket.sendmsg','socket.getaddrinfo'):raise RuntimeError('offline')
def run(code):
    if RESULT.exists():raise ValueError('previous run')
    rows=analyze(code);RESULT.mkdir()
    for k,v in rows.items():
        if v:write(RESULT/name(k),v)
    for r in rows['verdict']:print(r['track'],r['rank'],r['P'],r['Q'],r['m'],r['p_adjusted'],r['failure'])
    print('PASS',len(rows),len(rows['verdict']),sum(x['pass_all']for x in rows['verdict']))
if __name__=='__main__':sys.addaudithook(offline);run(sys.argv[1])
