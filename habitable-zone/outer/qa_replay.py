"""Offline-only release checks and fresh Gl 725 A computation in a temporary directory."""
import os,sys
for setting in ('VECLIB_MAXIMUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[setting]='1'
def offline(event,args):
    if event in {'socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'}:raise RuntimeError('offline replay')
sys.addaudithook(offline)
from qa_fetch import *
import shutil,tempfile,subprocess,argparse
SRC=Path(__file__).resolve().parent
DISC='240b527318ab5e668219ca1214b1b3640f4cda6859dde61b7c20d0102d0ae138'
NAMES='peaks transfer checkIR controls control_transfer control687 null stress omit halves proxies aliases alternative injections outcome quality'.split()
def validated():
    z=json.loads((SRC/'qa_manifest.json').read_bytes())
    if z['discovery']!=DISC or z['timing']!=AUTH:raise ValueError('registrations')
    for k,h in z['files'].items():
        p=Path(k)
        if p.is_symlink()or not p.resolve().is_relative_to(SRC)or dig(p)!=h:raise ValueError('input integrity '+k)
    a,b,c,q=opened(DISC)
    for r in q['attachments']:
        f=D/(r['fid']+'.json')
        if not f.exists():raise ValueError('missing imaging receipt')
        m=json.loads(f.read_bytes())
        if any(r[k]!=m[k]for k in r)or m['seal']!=DISC:raise ValueError('exposure')
        if 'digest'in m and dig(D/r['name'])!=m['digest']:raise ValueError('imaging bytes')
    pair=np.loadtxt(D/'TIC359676790I-cl20200115contrastcurve.txt')
    if pair.shape[1]!=2 or np.any(np.diff(pair[:,0])<=0):raise ValueError('contrast')
    print('Robo-AO pairs',len(pair),'contrast',np.round(np.interp([.2,.5,1.],*pair.T),3),flush=True)
    if any(num(z['bjd'])in q['DR1']for z in read(QA/'dr.csv')if z['object']==S):raise ValueError('wrong DR1 star')
    print('PASS',len(z['files']),'checksums. Retained',len(a),'SOPHIE,',len(b),'DR1,',len(c),'IR rows and',len(q['closed']),'unopened q05 rows.',flush=True)
    return z['files']
def compare(x,y):
    if dig(x)==dig(y):return
    u,v=read(x),read(y)
    if len(u)!=len(v):raise ValueError('row count')
    for i,(a,b)in enumerate(zip(u,v)):
        if set(a)!=set(b):raise ValueError('schema '+x.name)
        for k,s in a.items():
            if s==b[k]:continue
            if k in {'inst','arm','position','advance','sign','n','role','mode','rank','label','veto','choice','pipe','reduction'}:raise ValueError((x.name,i,k))
            x0,x1=float(s),float(b[k])
            if not np.isclose(x0,x1,atol=2.e-6,rtol=2.e-6,equal_nan=True):raise ValueError((x.name,i,k,x0,x1))
def rerun(files):
    products={QA/'results'/(k+'.csv')for k in NAMES}
    products.update(QA/'diagnostic'/(k+'.csv')for k in ['coherence','both','indicator','local','periods'])
    runner="""import sys,runpy
def blocked(event,args):
    if event in {'socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'}:raise RuntimeError('network unavailable')
sys.addaudithook(blocked)
sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0],run_name='__main__')
"""
    with tempfile.TemporaryDirectory(prefix='.qa-replay-',dir=SRC)as tmp:
        root=Path(tmp)
        for k in files:
            f=Path(k)
            if f in products:continue
            target=root/f;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(f,target)
        env=dict(os.environ,TMPDIR=tmp,XDG_CACHE_HOME=tmp,MPLCONFIGDIR=tmp,PYTHONDONTWRITEBYTECODE='1')
        env.pop('HIST',None);env.pop('PYTHONPATH',None)
        for args in [('qa_dates.py','--verify',AUTH),('qa_geometry.py',),('qa_diag.py',),('qa_fetch.py','--verify',DISC),('qa_sim.py',),('qa_scan.py',DISC),('qa_post.py',)]:
            subprocess.run([sys.executable,'-B','-c',runner,*args],cwd=root,env=env,check=True,stdout=subprocess.DEVNULL)
            print('PASS',args[0],flush=True)
        for p in sorted(products):compare(p,root/p)
        print('PASS',len(products),'rebuilt science tables. Network blocked.',flush=True)
if __name__=='__main__':
    os.chdir(SRC)
    p=argparse.ArgumentParser();p.add_argument('--local',action='store_true')
    cli=p.parse_args();files=validated()
    if cli.local:rerun(files)
