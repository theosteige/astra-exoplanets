"""Verify and regenerate HD 136352 date-only classifications without network or prior directories."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
def private(event,args):
    if event in ('socket.connect','socket.getaddrinfo','socket.sendto','socket.sendmsg','socket.bind'):raise RuntimeError('offline only')
sys.addaudithook(private)
from hw_schedule import *
ROOT=Path(__file__).resolve().parent
def compare(f,rows):
    saved=read(f)
    if len(saved)!=len(rows)or not rows:raise ValueError('shape '+str(f))
    for j,(r,x)in enumerate(zip(saved,rows)):
        if list(r)!=list(x):raise ValueError('columns')
        for k,val in r.items():
            if str(val)==str(x[k]):continue
            if k in ('jd','original_days','adjusted_days','phase_gap','p','k','k3','k10','z3','z10','z','z10best','z10worst','z_D','z_R','K')and np.isclose(float(val),float(x[k]),rtol=0,atol=1.e-7):continue
            raise ValueError((f,j,k,val,x[k]))
def replay(cmd):
    os.chdir(ROOT)
    m=json.loads(Path('hw_manifest.json').read_bytes())
    if m['time']!=FROZEN:raise ValueError('version')
    for k,v in m['files'].items():
        p=Path(k)
        if not p.resolve().is_relative_to(ROOT)or p.is_symlink()or not p.is_file()or dig(p)!=v:raise ValueError('integrity '+k)
    a=checked()
    if sum(map(len,a.values()))!=4116 or len(a)!=8:raise ValueError('count')
    print('PASS',len(m['files']),8,4116)
    if cmd=='--verify':return
    if cmd!='--local':raise ValueError('command')
    tabs=run()
    if set(tabs)!={Path(k).name for k in m['files']if Path(k).parent==OUT}:raise ValueError('outputs')
    for k,r in tabs.items():compare(OUT/k,r)
    n=tabs['check.csv'][0]
    if (n['records'],n['binned'],n['jd_floor'],n['distinct_new_groups'],n['eligible'])!=(1285,463,461,4,0):raise ValueError('feasibility')
    comp=Path('maunder');v=read(comp/'sensitivity.csv');star,=read(comp/'stars.csv')
    if len(v)!=140:raise ValueError('comparison')
    for r in v:
        k=.6 if r['scenario']=='published_mean'else num(star['K3'])*int(r['scenario'][:-2])/3.
        n=float(r['n_neid_D']);t=float(r['n_neid_R']);s=num(r['error_neid_ms'])
        if n+t!=122 or not np.allclose([k,k*np.sqrt(.5*(n/s**2+178/4.)),k*np.sqrt(.5*t/s**2)],list(map(float,[r['K'],r['z_D'],r['z_R']])),atol=1e-9,rtol=0):raise ValueError('power')
    print('PASS',len(tabs),'tables, 463 binned, 4 independent groups, 140 static checks')
if __name__=='__main__':replay(sys.argv[1]if len(sys.argv)>1 else '--local')
