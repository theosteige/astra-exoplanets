"""Offline analysis of just the registered, verified RO discovery series."""
from ro_screen import *
def filename(label):return label+('.csv'if label in ('controls','quality','peaks','verdict')else'.csv.gz')
def analyze(code,seal):
    data=load(code,seal)
    store,log,qa=reduce(data);z=screen(store);z['nightly']=log;z['quality']=qa
    if len(z['nulls'])!=12*NREP or len(z['verdict'])>16 or set(x['host']for x in z['verdict'])!={'HD','GJ'}:raise ValueError('result size')
    return z
def print_summary(z):
    for x in z['controls']:
        if x['tag']=='all':print(x['host'],x['planet'],*[round(float(x[k]),3)for k in ('z','reverse','freeQ','k')])
    for x in z['verdict']:
        print(x['host'],x['track'],x['rank'],*[round(float(x[k]),4)for k in ('P','Q','m','p_adjusted')],x['failure'])
    print('PASS',len(z),len(z['nulls']),len(z['verdict']),sum(x['pass_all']for x in z['verdict']))
def offline(event,args):
    if event in ('socket.connect','socket.bind','socket.sendto','socket.sendmsg','socket.getaddrinfo'):raise RuntimeError('offline')
def run(code,seal):
    if RESULT.exists():raise ValueError('sealed')
    enough();z=analyze(code,seal);enough();RESULT.mkdir()
    for name,rows in z.items():
        if rows:write(RESULT/filename(name),rows)
    print_summary(z)
if __name__=='__main__':sys.addaudithook(offline);run(*sys.argv[1:])
