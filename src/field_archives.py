"""Check for independent archived photometry and spectra. No logged-in services."""
from httpdata import *
import numpy as np,pandas as pd,io
from urllib.parse import urlencode
FIELDS={164767175:(26.209253,-18.401384),123664207:(89.746248,-21.575094),117938087:(None,None)}
ROOT=Path('ref/fields');ROOT.mkdir(exist_ok=True,parents=True)
SERVICES={'eso':'https://archive.eso.org/tap_obs/sync','esocat':'https://archive.eso.org/tap_cat/sync','ipac':'https://exoplanetarchive.ipac.caltech.edu/TAP/sync',
'koa':'https://koa.ipac.caltech.edu/TAP/sync','viz':'https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync',
'cfa':'https://vao.stsci.edu/SAO/TAP/sync'}
def query(site,q,key,silent=False):
    url=SERVICES[site]+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=' '.join(q.split())))
    dest=ROOT/f'{site}_{key}.csv'
    b=document(url,dest,lambda a:len(a)>0 and not a.lstrip().startswith(b'<'))
    v=pd.read_csv(io.BytesIO(b))
    if not silent:print(site,key,len(v),v.shape[1],b[:140],flush=True)
    return v
def field(tic):
    ra,dec=FIELDS[tic]
    if ra is None:
        h=json.loads(next((Path('data/lc')/str(tic)).glob('*.json')).read_text())
        return h['RA_OBJ'],h['DEC_OBJ']
    return ra,dec
def near(tic,rad=.01,x='ra',y='dec'):
    a,d=field(tic)
    return f"1=CONTAINS(POINT('ICRS',{x},{y}),CIRCLE('ICRS',{a},{d},{rad}))"
def esocheck(tic):
    a,d=field(tic)
    v=query('eso',f"""SELECT TOP 2000 instrument_name,target_name,t_min,dataproduct_type,obs_id,obs_collection,obs_release_date,calib_level,access_url
    FROM ivoa.ObsCore WHERE 1=INTERSECTS(s_region,CIRCLE('ICRS',{a},{d},.008))""",f'obs_{tic}')
    print(tic,v.groupby(['instrument_name','dataproduct_type']).size().to_dict())
def ipac(tic):
    for k in ['superwasptimeseries','kelttimeseries']:
        a,d=field(tic)
        query('ipac',f'SELECT * FROM {k} WHERE ra between {a-.018} and {a+.018} and dec between {d-.018} and {d+.018}',k+'_'+str(tic))
def inspect():
    a=query('esocat',"SELECT table_name FROM TAP_SCHEMA.tables","meta")
    print(a[a.table_name.str.lower().str.contains('ngts')])
if __name__=='__main__':
    if 'eso'in sys.argv:
        print(parallel(lambda f:f(),[inspect]+[lambda t=t:esocheck(t) for t in FIELDS],2))
    if 'ipac'in sys.argv:
        print(parallel(ipac,FIELDS,2))

def ngts(tic):
    return query('esocat','SELECT TOP 500 * FROM safcat.NGTS_SOURCE_CAT_V2 WHERE '+near(tic,.007,'RA_NGTS','DEC_NGTS'),f'ngts_{tic}')
if __name__=='__main__' and 'ngts' in sys.argv:print(parallel(ngts,FIELDS,2))
