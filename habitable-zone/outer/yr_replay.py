"""Offline verification, no discovery network or held-out measurement access."""
import os,sys
for name in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
def offline(event,args):
    if event in {'socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg','socket.bind'}:raise RuntimeError('network disabled')
sys.addaudithook(offline)
from yr_run import *
from yr_example import demo
from yr_power import run as geometry
from yr_calendar import report
from yr_screen import prepare
BASE=Path(__file__).resolve().parent
DIGEST='d3ee08f219b5fdb564990397ac100862c1ec1bfaa26ec5edf861e13b4ee5232b'
DATA='ee6a6d7a42d67613766d0b1fd63a8c6566379a6c97521065f1ff38bc62ff691e'
def compare(f,rows):
    a=read(f);b=[{k:str(v)for k,v in x.items()}for x in rows]
    if len(a)!=len(b):raise ValueError('row count '+str(f))
    for i,(x,y)in enumerate(zip(a,b)):
        if list(x)!=list(y):raise ValueError('schema '+str(f))
        for k,v in x.items():
            if v==y[k]:continue
            if k in ('id','role','source','star','key','sign','noise','night','pass_all','passes','recovered','block','mode','n','rank','failed','failures','kind'):raise ValueError((f,i,k))
            if not np.isclose(float(v),float(y[k]),rtol=2.e-6,atol=2.e-6,equal_nan=True):raise ValueError((f,i,k,v,y[k]))
def validate():
    path=Path('yr_manifest.json')
    m=json.loads(path.read_bytes())
    if m['discovery']!=DATA or m['allocation']!=DIGEST or m['dates']!=[CODE,HC,PP]:raise ValueError('invalid release')
    for k,h in m['files'].items():
        f=Path(k)
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(BASE)or dig(f)!=h:raise ValueError('integrity '+k)
    print('PASS',len(m['files']),'verified',flush=True)
    return m
def replay(mode):
    os.chdir(BASE);m=validate()
    if mode=='--verify':
        p,a=allowed(DIGEST,DATA);obs=raw(p,a,DIGEST,DATA)
        print('PASS',sum(len(z)for z in obs.values()),'D and retrospective control products',len(p['protected']),'sealed IDs')
        return
    if mode!='--local':raise ValueError('mode')
    out=execute(DIGEST,DATA)
    expected={Path(k)for k in m['files']if Path(k).parent==OUT}
    checked=set()
    for k,rows in out.items():
        if not rows:continue
        f=OUT/(k+('.csv.gz'if k in ['leaveout','nightly','injections']else'.csv'))
        if f not in expected:raise ValueError('unexpected result '+k)
        compare(f,rows);checked.add(f)
    if checked!=expected:raise ValueError('output set')
    compare(MASK/'synthetic.csv',demo())
    print('PASS',len(checked),'discovery tables and synthetic sign tests',flush=True)
if __name__=='__main__':replay(sys.argv[1]if len(sys.argv)>1 else'--local')
