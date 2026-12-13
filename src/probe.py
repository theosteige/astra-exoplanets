"""Read-only tests of archive endpoints and metadata."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,hashlib,json,time
from urllib.parse import quote
P=Path('ref')
TAP='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
def nasa(q):return TAP+'?query='+quote(q)+'&format=csv'
S='https://archive.stsci.edu/missions/tess/download_scripts/sector/'
TESS='https://stpubdata.s3.amazonaws.com/'
jobs={'tables':nasa('select table_name,description from TAP_SCHEMA.tables'),
      'nasa_toi':nasa('select * from toi'),'nasa_ps':nasa('select * from pscomppars'),
      'exo_toi':'https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv',
      'exo_ctoi':'https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv',
      'exo_koi':'https://exoplanetarchive.ipac.caltech.edu/docs/API_TOI_columns.html',
      'scripts':S,'s3':TESS+'?list-type=2&prefix=tess/public/tid/&delimiter=/',
      's3spoc':TESS+'?list-type=2&prefix=tess/public/hlsp/tess-spoc/&delimiter=/',
      'dr4':'https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='+quote("SELECT table_name,description FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4.%'"),
      'mast_tess':'https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_ffi-tp-lc-dv.html',
      'mast_td':'https://archive.stsci.edu/missions/tess/tid/',
      'mast_ts':'https://archive.stsci.edu/hlsps/tess-spoc/',
      'tess_eb':'https://tessebs.villanova.edu/',
      'viz':'https://vizier.cds.unistra.fr/viz-bin/asu-tsv?-source=IV/39/tic82&-out.max=2',
      'qlp':'https://archive.stsci.edu/hlsps/qlp/',
      'tcemast':'https://archive.stsci.edu/missions/tess/catalogs/tce/',
      'tesspoint':'https://tess.mit.edu/public/target_lists/target_lists.html'}
def get(it,skip=True):
    k,u=it
    p=P/(k+'.dat')
    if skip and p.exists():return
    try:
        r=requests.get(u,timeout=(10,100),headers={'User-Agent':'ArchivalTransitResearch/0.1 (public astronomy data)'})
        p.with_suffix('.json').write_text(json.dumps(dict(status=r.status_code,url=r.url,sha256=hashlib.sha256(r.content).hexdigest(),time=time.time(),size=len(r.content)),indent=1))
        if r.status_code==200:p.write_bytes(r.content)
        print(k,r.status_code,len(r.content),r.content[:62],flush=True)
    except Exception as e:print(k,str(e)[:185],flush=True)
def batch(jobs,n=4):
    with ThreadPoolExecutor(n) as p:list(p.map(get,jobs.items()))
if __name__=='__main__':batch(jobs)

