"""XR. Published solution and identity summaries only. No RV data or exposure dates."""
from nv_base import *
import shutil
XR=Path('xrayrv')
STARS={'HD 164922':('159019691','4582680493669880704','164922'),'HD 99492':('363549734','3812355294262255104','99492')}
def available():
    if shutil.disk_usage(Path.cwd()).free<9.3*1024**3+8*1024**2:raise ValueError('space')
    if (XR/'time_lock.json').exists():raise ValueError('sealed')
def orbital():
    available();XR.mkdir(exist_ok=True)
    p=XR/'orbits.csv';z=XR/'orbits.json'
    if z.exists()or p.exists():raise ValueError('done')
    fields='hostname hip_name tic_id gaia_dr3_id pl_name pl_orbper pl_orbpererr1 pl_orbpererr2 pl_tranmid pl_tranmiderr1 pl_orbtper pl_orbtpererr1 pl_orbeccen pl_orblper pl_rvamp pl_rvamperr1 pl_bmasse pl_bmasseerr1 st_teff st_rad st_mass st_rotp st_lum st_logg ra dec sy_pmra sy_pmdec pl_refname default_flag'.split()
    url='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    q='select '+','.join(fields)+" from ps where hostname in ('HD 164922','HD 99492')"
    meta,b=get(url,dict(query=q,format='csv'),timeout=45)
    if meta.get('status')==200 and b.startswith(b'hostname'):
        r=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
        if set(y['hostname']for y in r)!=set(STARS) or any(list(y)!=fields or y['tic_id'].split()[-1]!=STARS[y['hostname']][0]or y['gaia_dr3_id'].split()[-1]!=STARS[y['hostname']][1] for y in r):raise ValueError('identity')
        write(p,r);meta.update(out=dig(p),rows=len(r))
    jwrite(z,meta);print(meta.get('status'),meta.get('rows'))
if __name__=='__main__':orbital()
