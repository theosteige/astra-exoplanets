"""Static planet references, aliases and claim-file identifier checks, excluding measurement files."""
from nv_base import *
import tt_public,tt_reports
PRELIM=('LHS 1903','TOI-6255','TOI-1452','TOI-521','TOI-4438','TOI-1634','TOI-1695','TOI-1243',
        'TOI-1453','TOI-1416','TOI-6324','TOI-2134','TOI-5800','TOI-1260','TOI-654','TOI-663','TOI-2345','TOI-4010','Kepler-78')
def run():
    host={r['hostname']:r for r in read(D/'guard_priority.csv')}
    for k in PRELIM:
        if host[k]['k2']or host[k]['search']:raise ValueError(k)
    tic={k:host[k]['tic_id'].split()[-1]for k in PRELIM}
    names=','.join("'"+k+"'"for k in PRELIM)
    select='hostname,tic_id,pl_name,tran_flag,rv_flag,ttv_flag,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_orbeccen,pl_orblper,pl_rvamp,pl_rvamperr1,pl_bmasse,pl_bmasseerr1,st_rotp,pl_refname,default_flag'
    if not (D/'planets.csv.gz').is_file():
        d,b=get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query='select '+select+' from ps where hostname in ('+names+')',format='csv'),45)
        if d.get('status')!=200 or not b.startswith(b'hostname,tic_id,'):raise ValueError('NASA')
        (D/'planets.csv.gz').write_bytes(gzip.compress(b,mtime=0));jwrite(D/'planets.json',d)
    state=D/'claims.json';claims=json.loads(state.read_bytes())if state.is_file()else {}
    for k,t in tic.items():
        if k not in claims:
            try:r=tt_public.project(t)
            except Exception as ex:print('failed',k,type(ex).__name__,flush=True);continue
            claims[k]=r;jwrite(state,claims)
            print(k,r['source'],len(r['planet_parameters']),flush=True)
            time.sleep(1.2)
    objects=[dict(tic=t,name=name)for k,t in tic.items()for name in sorted(set([k,*claims.get(k,{}).get('host','').split(', ')]))if name]
    write(D/'objects.csv',objects)
    tt_reports.V=D
    if not (D/'reports.json').is_file():tt_reports.run()
if __name__=='__main__':run()
