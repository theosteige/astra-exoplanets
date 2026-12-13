"""Inventory public archival imaging and timing. Omit ephemeral links."""
from tic425_near import RA,DEC,LOC,body
from httpdata import *
from astropy.time import Time
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.utils import iers
from astropy import units as u
from urllib.parse import urlencode
import pandas as pd,numpy as np
from additional_surveys import query,H
iers.conf.auto_download=False
def lco():
    url='https://archive-api.lco.global/frames/?'+urlencode(dict(covers=f'POINT({RA} {DEC})',limit=100,configuration_type='EXPOSE',reduction_level=91))
    print('frame query',url,flush=True)
    fn=LOC/'lco_science.json.gz'
    if not fn.exists():
        pages=[];endpoint=url
        for j in range(90):
            if not endpoint:break
            r=ses().get(endpoint,timeout=(15,92))
            if r.status_code>=400: print(r.text[:285],flush=True)
            r.raise_for_status()
            d=r.json()
            print('LCO',j,d.get('count'),len(d['results']),flush=True)
            pages.extend([{k:v for k,v in f.items()if k not in ['url','version_set','url_download','versions','thumbnail_url']} for f in d['results']])
            endpoint=(url+'&offset='+str(len(pages))) if len(d['results'])==100 else None
            if j>0 and len(d['results']):assert pages[0]['id']!=d['results'][0]['id']
            if endpoint:time.sleep(.82)
        assert not endpoint
        b=json.dumps(dict(query=url,timestamp=time.time(),frames=pages)).encode()
        save(fn,gzip.compress(b))
    x=pd.DataFrame(json.loads(gzip.decompress(fn.read_bytes()))['frames'])
    print(len(x),x.columns.tolist()[:34],flush=True)
    if len(x)==0:return
    c={k.lower():k for k in x}
    key=next(c[k]for k in ['observation_date','date_obs','date-obs','dateobs']if k in c)
    clock=Time(pd.to_datetime(x[key],utc=True,format='mixed').dt.tz_localize(None).to_numpy(),format='datetime64',scale='utc',location=EarthLocation.from_geocentric(0.,0.,0.,unit=u.m))
    bt=clock.tdb+clock.light_travel_time(SkyCoord(RA,DEC,unit='deg'))
    y=pd.DataFrame(dict(bt=bt.jd-2457000,day=x[key].str[:10]))
    for k in ['id','site_id','observation_type','target_name','proposal_id','reduction_level','exposure_time','configuration_type','filter','obstype','siteid','object','rlevel','exptime']:
        if k in c:y[k]=x[c[k]]
    for j in range(3):
        m=body(j);y['hours'+str(j)]=24.*((y.bt-m.epoch+.5*m.period)%m.period-.5*m.period)
    y.to_csv(LOC/'lco_science.csv',index=False)
    gg=y.groupby('day')
    print(gg.bt.count().head().to_dict(),len(gg),np.nanmin(abs(y.hours0)))
    print(y[y.hours0.abs()<4.].head().to_string(index=False))
def vista():
    q="SELECT * FROM TAP_SCHEMA.tables WHERE table_name LIKE '%VHS%' OR table_name LIKE '%VVV%' OR table_name LIKE '%VISTA%'"
    x=query(H,q,'vhs_tables')
    print(x.table_name.tolist()[:42],flush=True)
def near():
    for table in ['safcat.VHS_CAT_V3','safcat.VHS_CAT_V2']:
        q=f"SELECT TOP 500 * FROM {table} WHERE RA2000 BETWEEN {RA-.012} AND {RA+.012} AND DEC2000 BETWEEN {DEC-.011} AND {DEC+.011}"
        x=query(H,q,table+'_425561347')
        x['r']=3600.*np.hypot((x.RA2000-RA)*np.cos(np.deg2rad(DEC)),x.DEC2000-DEC)
        x=x.sort_values('r')
        print(len(x),table,[k for k in x if 'MAG' in k][:10])
        print(x[['SOURCENAME','r','PSTAR','PSATURATED']+[k for k in x if 'APERMAG3' in k]].head(6).round(3).to_string(index=False))
        x.to_csv(LOC/(table+'.csv'),index=False)
if __name__=='__main__':
    import traceback
    for a in sys.argv[1:]:
        try:dict(lco=lco,vista=vista,near=near)[a]()
        except Exception:traceback.print_exc()
