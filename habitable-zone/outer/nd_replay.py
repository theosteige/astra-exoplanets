"""Offline verification of signed schedule, two screen policies, controls and results."""
import os,sys
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
def private(event,args):
    if event in {'socket.bind','socket.getaddrinfo','socket.connect','socket.sendto','socket.sendmsg'}:raise RuntimeError('offline only')
sys.addaudithook(private)
from nd_bound import *
from nd_adjust import AMENDED,AD,verify_adapter,correction,location,DATA,WIN
ADCODE='34be64ee54b499ffce25055a31a27037df1b7c098df037ff3ef40f0fe2f076b1'
from nd_calendar import run_plan
from nd_power import score
from nd_example import demo
from nd_trial import rehearsal
from nd_strict import audit
from nd_recheck import signed_example
BASE=Path(__file__).resolve().parent
TOP='1a213be305e73a3160050d99c3216a169b47afc1d1de7b2b643b53cdb1c5b973'
def compare(f,rows):
    a=read(f);b=[{k:str(v)for k,v in x.items()}for x in rows]
    if len(a)!=len(b):raise ValueError('row count '+str(f))
    for i,(x,y)in enumerate(zip(a,b)):
        if list(x)!=list(y):raise ValueError('schema '+str(f))
        for k,v in x.items():
            if v==y[k]:continue
            if k in ('id','role','source','star','key','sign','noise','night','pass_all','passes','recovered','block','mode','n','rank','failed','failures','kind','clear','prior','minimum_D_R_days'):raise ValueError((f,i,k))
            if not np.isclose(float(v),float(y[k]),rtol=2.e-6,atol=2.e-6,equal_nan=True):raise ValueError((f,i,k,v,y[k]))
def validate():
    root=Path('nd_manifest.json');q=json.loads(root.read_bytes())
    if q['adapter']!=ADCODE or q['discovery']!=DATA or TOP!=WIN or q['window']!=TOP or q['allocation']!=DRAFT or q['timing']!=CODE:raise ValueError('version')
    for k,h in q['files'].items():
        f=Path(k)
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(BASE)or dig(f)!=h:raise ValueError('integrity '+k)
    print('PASS',len(q['files']),'verified')
    return q
def replay(mode):
    os.chdir(BASE);m=validate();second=m['discovery']
    q=auth(TOP,second);verify_adapter(ADCODE)
    if mode=='--verify':
        n=raw(DRAFT,second)
        print('PASS',sum(map(len,n.values())),'D and control products',len(q['protected']),'sealed IDs')
        return
    if mode!='--local':raise ValueError('mode')
    run_plan()
    p,c=score();compare(PLAN/'power.csv.gz',p);compare(PLAN/'controls.csv',c)
    with contextlib.redirect_stdout(io.StringIO()):
        compare(PLAN/'demo.csv',demo());compare(PLAN/'tc_mock.csv',signed_example())
        for v,k in zip(audit(),['coverage.csv','veto_tests.csv','band.csv.gz']):compare(PLAN/k,v)
        for v,k in zip(rehearsal(),['window_coverage.csv.gz','rehearsal.csv']):compare(PLAN/k,v)
    expected={Path(k)for k in m['files']if Path(k).parent==OUT}
    result=dual(TOP,second);done=set()
    for k,v in result.items():
        if not v:continue
        f=filename(k)
        if f not in expected:raise ValueError('unexpected '+str(f))
        compare(f,v);done.add(f)
    if done!=expected:raise ValueError('missing outputs')
    expected={Path(k)for k in m['files']if Path(k).parent==AD}
    diag=set()
    for k,v in correction(ADCODE).items():
        if not v:continue
        f=location(k)
        if f not in expected:raise ValueError('unexpected '+str(f))
        compare(f,v);diag.add(f)
    if diag!=expected:raise ValueError('missing diagnostic')
    print('PASS',len(done),'primary and',len(diag),'diagnostic tables, both screens, calendar and rehearsal checks')
if __name__=='__main__':replay(sys.argv[1]if len(sys.argv)>1 else'--local')
