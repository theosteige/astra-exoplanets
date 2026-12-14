"""Offline execution of XR after exact identity authorization."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
os.environ.pop('HIST',None)
def offline(event,args):
    if event in ('socket.getaddrinfo','socket.connect','socket.bind','socket.sendto','socket.sendmsg'):raise RuntimeError('offline only')
sys.addaudithook(offline)
from xr_mock import *
def filename(k):return k+('.csv'if k in ('verdict','quality','controls','peaks')else'.csv.gz')
def compute(code,sealed):
    data=load(code,sealed)
    store,log,qa=reduce(data);z=screen(store,read_calendar())
    if len(z['nulls'])!=2*len(TAGS)*NREP or len(z['verdict'])>16 or set(r['host']for r in z['verdict'])!=set(ARM):raise ValueError('coverage')
    z['nightly']=log;z['quality']=qa
    return z
def print_summary(z):
    for x in z['controls']:
        if x['group']=='all':print(x['host'],x['planet'],*[round(float(x[k]),3)for k in ['z','reverse','q','k']])
    for r in z['verdict']:
        print(r['host'],r['track'],r['rank'],*[round(float(r[q]),4) for q in ['P','Q','m','adjusted']],r['failure'])
    print('PASS XR',len(z),len(z['nulls']),len(z['verdict']),sum(r['pass_all']for r in z['verdict']))
def run(code,sealed):
    if RESULT.exists():raise ValueError('analysis already done')
    checkspace();z=compute(code,sealed);checkspace();RESULT.mkdir()
    for k,r in z.items():
        if r:write(RESULT/filename(k),r)
    print_summary(z)
if __name__=='__main__':run(*sys.argv[1:])
