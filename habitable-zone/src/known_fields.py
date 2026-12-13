"""Fixed control set for the two external TESS sectors of EPIC 212609826."""
from public_records import *
IDLIST=[330621494,197221381,152701771,443616612]
LABEL=['K2-332 b','K2-124 b','K2-242 b','K2-43 b']
CAT=Path('refs/k2ext')
def catalogs():
    columns='pl_name,hostname,tic_id,ra,dec,sy_pmra,sy_pmdec,sy_tmag,sy_gaiamag,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandur,pl_trandep,pl_ratror,pl_refname,default_flag'
    q=f"SELECT {columns} FROM ps WHERE pl_name in ("+', '.join(repr(s)for s in LABEL)+')'
    b=fetch(CAT/'controls.csv','https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(dict(query=q,format='csv')))
    if b:
        for r in csv.DictReader(io.StringIO(b.decode())):
            print(r['pl_name'],r['default_flag'],r['pl_orbper'],r['pl_orbpererr1'],r['pl_tranmid'],r['pl_trandur'],r['pl_trandep'],r['pl_refname'][-55:])
    high=f"SELECT {columns} FROM ps WHERE pl_name IN ('HATS-7 b','TOI-5143 c')"
    fetch(CAT/'high.csv','https://exoplanetarchive.ipac.caltech.edu/TAP/sync?'+urlencode(dict(query=high,format='csv')))
    for i in (46,91):
        b=fetch(CAT/f'ffi{i}.sh',f'https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{i}_ffic.sh',allow=65000000)
        if b:
            print(i,len(b),b[:86],b[-72:])
if __name__=='__main__':catalogs()
