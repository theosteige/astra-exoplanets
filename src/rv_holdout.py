"""Availability of later archival spectroscopy. No access to the velocities here.
Use public ESO observation times and coordinates for triage. Spectra are used
only after documenting a predictive test for the chosen stars.
"""
from httpdata import *
from rv_nights import ROOT,cohorts
from urllib.parse import urlencode,quote
import numpy as np,pandas as pd,io
from scipy.spatial import cKDTree
O=Path('data/rv/followup');O.mkdir(exist_ok=True)
def metadata(arm='HARPS',lo=59580,hi=61580):
    sql=f"SELECT instrument_name,target_name,s_ra,s_dec,t_min,t_exptime,obs_id,obs_publisher_did,obs_collection,obs_release_date,calib_level,access_url FROM ivoa.ObsCore WHERE instrument_name='{arm}' AND dataproduct_type='spectrum' AND t_min>={lo} AND t_min<{hi} AND calib_level>=2"
    u='https://archive.eso.org/tap_obs/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=200000,QUERY=sql),quote_via=quote)
    b=document(u,O/f'list_{arm}_{lo}_{hi}.csv.gz',lambda b:b.startswith(b'instrument_name,'),gz=True)
    x=pd.read_csv(io.BytesIO(b),low_memory=False)
    assert len(x)<200000
    print(arm,lo,hi,len(x),x.t_min.min(),x.t_min.max(),x.obs_collection.value_counts().to_dict(),flush=True)
    return x
def unit(a,d):
    a=np.deg2rad(a);d=np.deg2rad(d)
    return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
def match():
    z=cohorts().reset_index()
    h=pd.concat([pd.read_csv(p,low_memory=False)for p in O.glob('list_*.csv.gz')],ignore_index=True)
    h=h.dropna(subset=['s_ra','s_dec','t_min']).drop_duplicates('obs_publisher_did').copy()
    z['ra24']=(z.ra16+8.*z.pmra/(3.6e6*np.cos(np.deg2rad(z.dec16))))%360
    z['dec24']=z.dec16+8.*z.pmdec/3.6e6
    s=cKDTree(unit(z.ra24,z.dec24));dr,i=s.query(unit(h.s_ra,h.s_dec))
    h['sep24']=dr*206264.806
    h['tic']=z.tic.values[i];h=h[h.sep24<25.].copy()
    u=z.set_index("tic").loc[h.tic]
    dt=(h.t_min.to_numpy()-57388.)/365.25
    h['off']=np.hypot((h.s_ra.values-u.ra16.values)*np.cos(np.deg2rad(u.dec16.values))*3600.-dt*u.pmra.values/1.e3,
                       (h.s_dec.values-u.dec16.values)*3600.-dt*u.pmdec.values/1.e3)
    h['available']=pd.to_datetime(h.obs_release_date,utc=True,errors='coerce',format='mixed')<pd.Timestamp('2026-12-13',tz='UTC')
    h['night']=np.floor(h.t_min+.5).astype(int)
    h['known_cut']=h.t_min>59620.
    h=h.sort_values(['tic','t_min'])
    h.to_csv(ROOT/'later_eso.csv',index=False)
    v=h[h.available&h.known_cut&(h.off<10.)].copy()
    a=v.groupby(['tic','instrument_name']).night.nunique().unstack().fillna(0).astype(int)
    a.to_csv(ROOT/'later_count.csv')
    print(a.sum(),len(a))
    print(a.sort_values('HARPS',ascending=False).head(6))
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='match':match()
        else:
            a=arg.split(':')
            if len(a)==1:metadata(a[0])
            else:metadata(a[0],int(a[1]),int(a[2]))
