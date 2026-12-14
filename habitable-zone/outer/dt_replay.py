"""Offline DT verification and numerical replay, no access to raw archives or external caches."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
def offline(name,details):
    if name in ('socket.connect','socket.getaddrinfo','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('offline only')
sys.addaudithook(offline)
from dt_search import *
import dt_sim
ROOT_DIR=Path(__file__).resolve().parent
D_CODE='2ac742a93b6c7be60143253183a8e932f932ae3e0cd7a76df704b3474e6e1edb'
def compare(p,v):
    old=read(p)
    if len(old)!=len(v):raise ValueError('length '+str(p))
    for j,(x,y)in enumerate(zip(old,v)):
        if list(x)!=list(y):raise ValueError('keys '+str(p))
        for k,z in x.items():
            a=y[k]
            if z==str(a):continue
            if k in ('name','key','tag','role','night','id','recno','identifier','obs','products','primary','exploratory','promote','rank','null','draw','veto','part','arm','rejects','sign','grid','fail'):raise ValueError((p,k,j))
            if not np.isclose(float(a),float(z),rtol=2e-7,atol=1e-7,equal_nan=True):raise ValueError((p,k,j))
def verify_all():
    m=json.loads(Path('dt_manifest.json').read_bytes())
    if m['code']!=D_CODE or m['timing']!=CODE:raise ValueError('stages')
    for name,h in m['files'].items():
        p=Path(name)
        if not p.is_file()or p.is_symlink()or not p.resolve().is_relative_to(ROOT_DIR)or dig(p)!=h:raise ValueError('input '+name)
    data=opened(D_CODE);print('PASS',len(m['files']),len(data['carm']),len(data['cls']));return data
def run(arg):
    os.chdir(ROOT_DIR);data=verify_all()
    if arg=='--verify':return
    if arg!='--local':raise ValueError('usage')
    v=roles();compare(U/'roles.csv',v);compare(U/'forecast_power.csv',simulate(series(v),read(U/'stars.csv')[0]))
    a=rehearse();old=json.loads((U/'rehearsal.json').read_bytes())
    for u,x in zip(a['selection'],old['selection']):
        for k in ['P','Q','amp','msini']:
            if not np.isclose(u[k],x[k],rtol=1.e-7):raise ValueError('rehearsal')
    if [r['fail']for r in a['scores']]!=[r['fail']for r in old['scores']]:raise ValueError('guard')
    compare(U/'injected.csv',dt_sim.run())
    d=study(data);assert set(d)=={p.name.split('.')[0]for p in RESULT.glob('*.csv*')}
    for k,w in d.items():compare(RESULT/(k+('.csv.gz'if k in ('nightly','deletions','maxima')else'.csv')),w)
    print('REPLAY',len(d),'science outputs',len(d['maxima']),'paired maximum draws',sum(w['promote']for w in d['admission']),'promotions')
if __name__=='__main__':run(sys.argv[1])
