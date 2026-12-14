"""Portable network-disabled XR replay. --local runs D analysis. --full adds every mock trial."""
import os,sys
from pathlib import Path
DIR=Path(__file__).resolve().parent
os.chdir(DIR)
from xr_run import *
from xr_confirm import ALLOC
def compare(path,generated):
    reference=read(path)
    if len(reference)!=len(generated):raise ValueError(str(path)+' count')
    for i,(x,y)in enumerate(zip(reference,generated)):
        if list(x)!=list(y):raise ValueError((str(path),'fields'))
        for k,z in y.items():
            w=x[k]
            if str(z)==w:continue
            if k=='aux':
                r=json.loads(w);g=json.loads(z)
                if set(r)!=set(g):raise ValueError((str(path),'columns'))
                for j in r:
                    if r[j]==g[j]:continue
                    if r[j]is None or g[j]is None or not np.isclose(float(r[j]),float(g[j]),rtol=1.e-8,atol=1.e-9):raise ValueError('aux '+str(j))
                continue
            if isinstance(z,str)or k in ('host','arm','source','night','n','phase_name','pass_all','pass_strict','failure','internal','veto','rank','id','role','recno','bjd','date','nobs','rep','group','planet','periods','display'):raise ValueError((str(path),i,k))
            if not np.isclose(float(w),z,rtol=5.e-7,atol=3.e-7,equal_nan=True):raise ValueError((str(path),i,k))
def chronology():
    from xr_overlap import build as calendar_build
    d=calendar_build(dates());plan=plan_rows(d)
    for k,v in d.items():compare(CAL/k,v)
    compare(XR/'conditional.csv',geometry_static())
    for k,v in summary(plan).items():compare(OUT/k,v)
    compare(MOCK/'mask.csv.gz',prior_grid())
    print('coverage',len(plan),Counter(x['role']for x in plan),flush=True)
def geometry_static():
    from xr_geometry import geometry as project
    return project()
def mocks():
    q=rehearsal();compare(MOCK/'paired.csv',q)
    v=runfull(65,True);compare(MOCK/'masked.csv',v['verdict'])
    x=runfull();compare(MOCK/'full.csv',x['verdict']);compare(MOCK/'controls.csv',x['controls'])
    print('synthetic',len(q),sum(x['correct']for x in q),sum(x['localized']for x in q),flush=True)
def main(mode):
    m=json.loads(Path('xr_manifest.json').read_bytes())
    if m['allocation']!=ALLOC or m['time_lock']!=CODE:raise ValueError('role')
    for name,h in m['files'].items():
        p=Path(name)
        if p.is_symlink()or not p.resolve().is_relative_to(DIR)or dig(p)!=h:raise ValueError(name)
    print('manifest',len(m['files']),flush=True);seal=m['confirmation']
    if mode=='--verify':load(ALLOC,seal);return
    if mode not in ('--local','--full'):raise ValueError('option')
    chronology()
    if mode=='--full':mocks()
    t=compute(ALLOC,seal);expected=[]
    for label,rows in t.items():
        if rows:expected.append(filename(label));compare(RESULT/filename(label),rows)
    if sorted(expected)!=sorted(p.name for p in RESULT.iterdir()if p.is_file()):raise ValueError('inventory')
    print('PASS XR',len(expected),'tables',len(t['nulls']),'null maxima',len(t['verdict']),'evaluations',sum(r['pass_all']for r in t['verdict']),'promotions')
if __name__=='__main__':main(sys.argv[1])
