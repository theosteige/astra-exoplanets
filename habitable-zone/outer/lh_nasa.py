"""NASA Exoplanet Archive static solution table. No per-epoch data."""
from lh_meta import *
def run():
    base='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    names='pl_name,hostname,tic_id,gaia_dr3_id,st_mass,st_masserr1,st_rad,st_raderr1,st_teff,st_tefferr1,st_rotp,st_rotperr1,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandur,pl_trandurerr1,pl_trandep,pl_rade,pl_ratror,pl_ratdor,pl_imppar,pl_orbincl,pl_orbeccen,pl_orbeccenerr1,pl_orblper,pl_bmasse,pl_bmasseerr1,pl_rvamp,pl_refname'
    r=requests.get(base,params=dict(query="SELECT "+names+" FROM ps WHERE hostname='LHS 1903' AND default_flag=1",format='csv'),timeout=(8,45));r.raise_for_status()
    if len(r.content)>50000 or '1903 e'not in r.text:raise ValueError('response')
    (P/'nasa.csv').write_bytes(r.content)
    (P/'nasa.json').write_text(json.dumps(dict(uri=r.url,sha=hashlib.sha256(r.content).hexdigest(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2,sort_keys=True)+'\n')
if __name__=='__main__':run()
