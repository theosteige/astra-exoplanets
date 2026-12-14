"""NASA static default solution metadata for four targets, no individual observing epochs."""
from nv_base import *
def run():
    if (D/'allocation.json').is_file():raise FileExistsError
    cols=['hostname','pl_name','tran_flag','rv_flag','pl_tranmid','pl_tranmiderr1','pl_orbper','pl_orbpererr1','pl_trandur','pl_trandurerr1','pl_orbeccen','pl_orblper','pl_rvamp','pl_rvamperr1','pl_bmasse','pl_bmasseerr1','st_mass','st_masserr1','st_masserr2','st_rad','st_raderr1','st_raderr2','st_teff','st_tefferr1','st_tefferr2','st_rotp','st_rotperr1','pl_refname']
    hosts=[r['host']for r in read(D/'tables.csv')[:4]]
    q='SELECT '+','.join(cols)+' FROM ps WHERE default_flag=1 AND hostname IN ('+','.join("'"+k+"'"for k in hosts)+')'
    d,b=get('https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query=q,format='csv'))
    if d.get('status')!=200 or not b.startswith(b'hostname,pl_name,'):raise ValueError('NASA')
    (D/'static.csv').write_bytes(b);jwrite(D/'static.json',d)
    y=read(D/'static.csv');assert len(y)==7 and {x['hostname']for x in y}==set(hosts)
    print([(x['pl_name'],x['pl_trandur'],x['pl_rvamp'],x['st_rotp'])for x in y])
if __name__=='__main__':run()
