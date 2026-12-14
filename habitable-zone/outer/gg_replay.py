"""Verify all GG checksums and optionally reproduce the complete D-only analysis locally."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
os.environ.pop('HIST',None)
def no_network(event,args):
    if event in ('socket.getaddrinfo','socket.connect','socket.bind','socket.sendto','socket.sendmsg'):raise RuntimeError('disconnected')
sys.addaudithook(no_network)
from pathlib import Path
DIR=Path(__file__).resolve().parent
os.chdir(DIR)
import gg_synthetic,gg_select
from gg_run import *
from gg_retry import FIRST,SECOND,RETRY,NEW,bind
def compare(dest,rows):
    old=read(dest)
    if len(old)!=len(rows):raise ValueError('length '+str(dest))
    for i,(x,y)in enumerate(zip(old,rows)):
        if list(x)!=list(y):raise ValueError('fields '+str(dest))
        for k,w in x.items():
            z=y[k]
            if str(z)==w:continue
            if k=='aux':
                a=json.loads(w);b=json.loads(z)
                if set(a)!=set(b):raise ValueError('auxiliary schema')
                for v in a:
                    if a[v]!=b[v]and not np.isclose(a[v],b[v],rtol=1.e-8,atol=1.e-9,equal_nan=True):raise ValueError('auxiliary '+v)
                continue
            if isinstance(z,str)or k in ('arm','inst','rank','sign','pass_all','n','i','label','track','phase_name','bjd','night','role','veto','src','method','reference','mode','failure','P0'):raise ValueError((str(dest),i,k))
            if not np.isclose(float(w),z,rtol=5.e-7,atol=2.e-7,equal_nan=True):raise ValueError((str(dest),i,k))
def main(mode):
    doc=json.loads(Path('gg_manifest.json').read_bytes())
    if doc['allocation']!=FIRST or doc['time_lock']!=CODE or doc['amendment']!=CODE2:raise ValueError('capsule')
    for relative,h in doc['files'].items():
        p=Path(relative)
        if not p.resolve().is_relative_to(DIR)or p.is_symlink()or dig(p)!=h:raise ValueError(relative)
    print('manifest',len(doc['files']),flush=True)
    if doc["confirmation"]!=SECOND:raise ValueError("confirmation")
    bind(doc["retry"])
    if mode=="--verify":return
    if mode!='--local':raise ValueError('use --local or --verify')
    compare(OUT/'power.csv',gg_select.power())
    compare(U/'rehearsal.csv',gg_synthetic.test())
    result=analyze(FIRST,doc["confirmation"]);expected=[]
    for k,v in result.items():
        if v:
            expected.append(name(k));compare(RESULT/name(k),v)
    if set(expected)!={x.name for x in RESULT.iterdir()if x.is_file()}:raise ValueError('output set')
    print('PASS',len(expected),'outputs',len(result['nulls']),'D nulls',sum(x['pass_all']for x in result['verdict']),'promotions')
if __name__=='__main__':main(sys.argv[1])
