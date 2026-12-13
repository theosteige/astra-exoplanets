"""Check public ground-based time series for additional epochs of HIP 8152."""
from hip_other import *
from pathlib import Path
from urllib.parse import urlencode
import requests
from astropy.coordinates import SkyCoord
from astropy import units as u
LOC=SkyCoord(26.209253,-18.401384,unit='deg')
HOST='https://exoplanetarchive.ipac.caltech.edu/'
def public(url,params,key):
    path=P/(key+'.dat')
    if path.exists():return path.read_bytes()
    resp=requests.get(url,params=params,timeout=(12,80))
    print(key,resp.status_code,len(resp.content),resp.content[:104],flush=True)
    if resp.ok and len(resp.content)>0 and not resp.content.lstrip().startswith(b'<'):
        save(path,resp.content)
        save(path.with_suffix('.dat.json'),json.dumps(dict(url=resp.url,sha256=sha(resp.content),time=time.time()),indent=1).encode())
        return resp.content
def ipac(key):
    req=dict(table=key,where='ra between 26.19 and 26.23 and dec between -18.42 and -18.38',format='csv')
    v=public(HOST+'cgi-bin/nstedAPI/nph-nstedAPI',req,'ipac_'+key)
    if v is not None:
        try:
            a=pd.read_csv(io.BytesIO(v))
            print(key,a.shape,','.join(a.columns[:10]),flush=True)
        except Exception as ex:print(key,repr(ex)[:100])
    req=dict(query=f"select top 1000 * from {key} where ra between 26.19 and 26.23 and dec between -18.42 and -18.38",format='csv')
    v=public(HOST+'TAP/sync',req,'ipactap_'+key)
    if v is not None:
        try:
            a=pd.read_csv(io.BytesIO(v))
            print(key,'TAP',a.shape,','.join(a.columns[:10]),flush=True)
        except Exception as ex:print(key,repr(ex)[:100])
def main():
    for k in ['superwasptimeseries','kelttimeseries']:
        try:ipac(k)
        except Exception as ex:print('failed',k,str(ex)[:150])
if __name__=='__main__':main()
