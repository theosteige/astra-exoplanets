"""Inventory DACE CHEOPS public visits. Never downloads fluxes."""
from pathlib import Path
from datetime import datetime,timezone
import pandas as pd
import json,gzip,hashlib,requests
from scipy.spatial import cKDTree
import numpy as np
K=Path('kbridge')
assert not (K/'roster.json').exists()
meta=K/'metadata';meta.mkdir(parents=True,exist_ok=True)
p=meta/'cheops_visits.json.gz'
if not p.is_file():
    for limit in [50000,20000]:
        r=requests.get('https://cheops-webapp-pg.obsuksprd2.unige.ch/search',params={'limit':limit,'filters':'{}','sort':'{}'},headers={'Accept':'application/json'},timeout=80)
        if r.ok:break
    r.raise_for_status()
    j=r.json()
    x={d['variableName']:next(v for k,v in d.items() if k.endswith('Values')) for d in j['parameters'] if d['variableName'] in ('visit_id','obj_id_catname','date_mjd_start','date_mjd_end','file_key','bjd_start','bjd_end','ra_deg','dec_deg','teff_k','obs_total_exptime','status_published','db_lc_available')}
    p.write_bytes(gzip.compress(json.dumps(x,separators=(',',':')).encode(),mtime=0))
    (meta/'cheops_source.json').write_text(json.dumps(dict(url=r.url,time_utc=datetime.now(timezone.utc).isoformat(),response_sha256=hashlib.sha256(r.content).hexdigest(),subset_sha256=hashlib.sha256(p.read_bytes()).hexdigest()),indent=2)+'\n')
d=pd.DataFrame(json.loads(gzip.decompress(p.read_bytes())))
t=pd.read_csv(K/'eligible.csv')
def unit(ra,dec):
    u=np.radians(ra);v=np.radians(dec)
    return np.column_stack([np.cos(u)*np.cos(v),np.sin(u)*np.cos(v),np.sin(v)])
print('visits',len(d),d.status_published.value_counts().to_dict())
d=d[d.status_published & d.db_lc_available & d.ra_deg.notna() & d.dec_deg.notna()].copy()
a,i=cKDTree(unit(t.ra,t.dec)).query(unit(d.ra_deg,d.dec_deg))
d['sep']=np.rad2deg(2*np.arcsin(a/2))*3600
d['epic']=t.epic.values[i];d['tic']=t.tic.values[i]
d=d[d.sep<60].copy()
d.to_csv(K/'cheops.csv',index=False)
print('eligible',len(d),d.groupby(['epic','obj_id_catname']).size().sort_values(ascending=False).head(30))
