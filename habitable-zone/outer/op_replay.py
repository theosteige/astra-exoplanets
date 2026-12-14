"""Air-gapped GJ 411 verification using only sealed release files, without mutating them."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
def offline(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('network disabled')
sys.addaudithook(offline)
from pathlib import Path
DIR=Path(__file__).resolve().parent
os.chdir(DIR)
from op_run import *
from op_confirm import FIRST
import op_rehearsal,op_assess
def compare(key,table):
    v=read(key)
    if len(v)!=len(table):raise ValueError('length '+str(key))
    for j,(x,y)in enumerate(zip(v,table)):
        if list(x)!=list(y):raise ValueError('field order '+str(key))
        for k,w in x.items():
            z=y[k]
            if w==str(z):continue
            if k in ('name','id','key','recno','status','star','label','track','rank','i','tag','role','inst','pass_all','night','veto','n','source','season','ngrid','mode','fail','possible','alias_name','target','time','reason','extra','failure','noise_name'):raise ValueError((key,j,k))
            if k=='aux':
                d=json.loads(w);q=json.loads(z)
                if set(d)!=set(q):raise ValueError('aux keys')
                for a,b in d.items():
                    if b!=q[a]and not np.isclose(b,q[a],rtol=1.e-8,atol=1.e-9):raise ValueError('aux')
                continue
            if not np.isclose(float(w),float(z),rtol=5.e-7,atol=2.e-7,equal_nan=True):raise ValueError((key,j,k))
def check():
    m=json.loads(Path('op_manifest.json').read_bytes())
    if m['allocation']!=FIRST or m['timing']!=CODE:raise ValueError('seal')
    for path,digest in m['files'].items():
        f=Path(path)
        if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(DIR)or dig(f)!=digest:raise ValueError('input '+str(f))
    second=m['release'];q=authorized(FIRST,second)
    for t in q['new_D']:proof(t,FIRST,second)
    print('PASS',len(m['files']),[z['n']for z in q['new_D']],len(q['reserve_only']))
    return second
def run(cmd):
    second=check()
    if cmd=='--verify':return
    if cmd!='--local':raise ValueError('use --local or --verify')
    # Reconcile the original date-only joins, local-night grouping and upper-bound sensitivities.
    t,p,r,e=report(False)
    for f,x in [('summary.csv',t),('pairs.csv',p),('record.csv.gz',r),('proposed.csv',e),('bins.csv',binning([x for x in r if x['possible']in ('D','D?')]))]:compare(CAL/f,x)
    compare(A/'existing_power.csv',op_assess.run(False))
    z=op_rehearsal.run(False);old=json.loads((CAL/'rehearsal.json').read_bytes())
    for scope in TRACKS:
        for k in z[scope]:
            if not np.isclose(z[scope][k],old[scope][k],rtol=1.e-6,atol=1.e-6):raise ValueError('simulation '+scope+' '+k)
    y=analyze(FIRST,second)
    if {name(k)for k,w in y.items()if w}!={f.name for f in RESULT.glob('*.csv*')}:raise ValueError('output names')
    for k,w in y.items():
        if w:compare(RESULT/name(k),w)
    print('REPLAY',len(y),'science outputs',len(y['nulls']),'paired null maxima',sum(x['pass_all']for x in y['verdict']),'promotions')
if __name__=='__main__':run(sys.argv[1])
