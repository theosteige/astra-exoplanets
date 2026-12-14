"""Verify all RO checksums and optionally reproduce the complete D-only analysis locally."""
import os,sys
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
os.environ.pop('HIST',None)
def no_network(event,args):
    if event in ('socket.getaddrinfo','socket.connect','socket.bind','socket.sendto','socket.sendmsg'):raise RuntimeError('disconnected')
sys.addaudithook(no_network)
from pathlib import Path
DIR=Path(__file__).resolve().parent
os.chdir(DIR)
from ro_mock import *
from ro_confirm import SCOPE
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
    doc=json.loads(Path('ro_manifest.json').read_bytes())
    if doc['allocation']!=SCOPE or doc['time_lock']!=TLOCK or doc['amendment']!=T2:raise ValueError('capsule')
    for relative,h in doc['files'].items():
        p=Path(relative)
        if not p.resolve().is_relative_to(DIR)or p.is_symlink()or dig(p)!=h:raise ValueError(relative)
    print('manifest',len(doc['files']),flush=True)
    seal=doc['confirmation']
    load(SCOPE,seal)
    if mode=='--verify':return
    if mode!='--local':raise ValueError('--verify or --local')
    compare(RO/'calendar_only.csv',initial())
    with np.errstate(invalid='ignore'):
        first=evaluate()
    for k,v in first.items():
        if k=='power.csv':
            # The ill-conditioned original masked check is recorded, not used.
            ref=read(CAL/k)
            if len(ref)!=len(v):raise ValueError('calculation')
            for a,b in zip(ref,v):
                if a['name']=='R_disjoint'and a['hard']=='1':
                    if b['rank']!=20 or b['dates']!=21:raise ValueError('failed design')
                    if abs(b['worst50'])>1.e-6 or abs(float(a['worst50']))>1.e-6:raise ValueError('invalid low-rank check')
                    if a['worst50']!='nan' or np.isfinite(b['worst50']):raise ValueError('failed check did not reproduce')
        compare(CAL/k,v)
    compare(COND/'calendar.csv',mk());compare(COND/'sensitivity.csv',summary(mk()))
    compare(RO/'mock.csv',test())
    result=analyze(SCOPE,seal);expected=[]
    for k,v in result.items():
        if v:
            expected.append(filename(k));compare(RESULT/filename(k),v)
    if set(expected)!={x.name for x in RESULT.iterdir()if x.is_file()}:raise ValueError('output set')
    print('PASS',len(expected),'outcomes',len(result['nulls']),'null maxima',len(result['discrete']),'exact patterns',sum(x['pass_all']for x in result['verdict']),'promotions')
if __name__=='__main__':main(sys.argv[1])
