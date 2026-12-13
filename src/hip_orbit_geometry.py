"""Spacecraft orbital phase of each putative transit using JPL Horizons.
Positions relative to Earth's centre, direct numerical comparison to perigee.
"""
from hip_phot import *
from urllib.parse import urlencode
from scipy.signal import find_peaks
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.constants import c
from astropy.time import Time
from astropy import units as u
from astropy.io import fits
from pixels import TP
from hip_other import GID
from gaia import G
ENDPOINT='https://ssd.jpl.nasa.gov/api/horizons.api?'
ORB=IN/'orbit'
ORB.mkdir(exist_ok=True)
def vectors(sec,epoch):
    day=int(np.floor(epoch+2457000))
    args=dict(COMMAND='-95',CENTER='500@399',EPHEM_TYPE='VECTORS',OBJ_DATA='NO',MAKE_EPHEM='YES',
              VEC_TABLE='2',REF_PLANE='FRAME',CSV_FORMAT='YES',OUT_UNITS='KM-S',START_TIME=f'JD{day-18}',STOP_TIME=f'JD{day+19}',STEP_SIZE='30 m')
    url=ENDPOINT+'format=json&'+urlencode({k:"'"+v+"'" for k,v in args.items()})
    b=document(url,ORB/f'geo_{sec}.json',lambda b:b'$$SOE' in b and b'$$EOE' in b)
    a=json.loads(b)['result']
    assert 'TESS' in a.split('$$SOE')[0]
    data=pd.read_csv(io.StringIO(a.split('$$SOE')[1].split('$$EOE')[0]),header=None).iloc[:,:8]
    data.columns='jd date x y z vx vy vz'.split()
    return data
def calc(sec,mid):
    a=vectors(sec,mid)
    t=a.jd.values-2457000.;r=a[['x','y','z']].values
    v=CubicSpline(t,r,axis=0)
    D=np.linalg.norm(r,axis=1)
    # Perigee minima polished on interpolated vectors.
    peaks=find_peaks(-D,distance=9*48)[0]
    peri=np.array([minimize_scalar(lambda y:np.linalg.norm(v(y)),bounds=(t[i]-.1,t[i]+.1),method='bounded',options={'xatol':1.e-8}).x for i in peaks])
    with fits.open(TP/str(HIP)/f'{sec:03d}.fits') as f:
        s=f[1].data
        mask=np.isfinite(s['TIME']+s['TIMECORR'])
        dt=np.interp(mid,s['TIME'][mask],s['TIMECORR'][mask])
    t0=mid-dt
    epoch=Time(2457000+t0,format='jd',scale='tdb')
    tab=pd.read_csv(G/'hip_unrestricted.csv.gz')
    star=tab[tab.source_id==GID].iloc[0]
    n=SkyCoord(star.ra*u.deg,star.dec*u.deg).cartesian.xyz.value
    earth=get_body_barycentric('earth',epoch).xyz.to_value(u.km)
    lt=np.dot(earth+v(t0),n)/c.to_value(u.km/u.s)
    assert abs(lt-dt*86400)<2.
    moon=get_body_barycentric('moon',epoch).xyz.to_value(u.km)
    sun=get_body_barycentric('sun',epoch).xyz.to_value(u.km)
    def angle(q):return np.degrees(np.arccos(np.dot(q,n)/np.linalg.norm(q)))
    angE=angle(-v(t0));angM=angle(moon-earth-v(t0))
    ii=np.searchsorted(peri,t0)
    assert ii>0 and ii<len(peri)
    lo,hi=peri[ii-1:ii+1]
    last,until=t0-lo,hi-t0
    o=native(sec);tt=o['TIME'];q=o['QUALITY']
    which=(abs(tt-mid)<.1245)
    idx=np.where(which&(q==0)&np.isfinite(o['PDCSAP_FLUX']))[0]
    use=(abs(tt-mid)<.42)
    tmin=np.min(abs(tt[use&(q>0)]-mid),initial=np.inf)
    order=tt[use];gaps=np.flatnonzero(np.diff(order)>.008)
    return dict(sec=sec,bjd=mid,space_tdb=t0,lighttime=dt*86400.,check_sec=lt-dt*86400,km=np.linalg.norm(v(t0)),
       perigee_tdb=lo,following_tdb=hi,orbit=hi-lo,from_peri=last,to_peri=until,phase=last/(hi-lo),
       earth=angE,moon=angM,sun=angle(sun-earth-v(t0)),clean_minutes=len(idx)*2,total_min=which.sum()*2,nearest_flag=24*tmin,
       largegap=np.sum(np.diff(order)[gaps])*24.,bg_transit=np.nanmedian(o['SAP_BKG'][which]),
       bg_side=np.nanmedian(o['SAP_BKG'][use&~which]))
def run():
    a=pd.read_csv(OUT/'chains/hybrid_gp_high_params.csv').set_index('par')['median']
    rows=[]
    for sec in [30,97,107,108,3]:
        j=round((MID[sec]-a.t0)/a.p)
        out=calc(sec,a.t0+a.p*j)
        rows.append(out)
        print(sec,'phase',round(out['phase'],4),'days near',round(min(out['from_peri'],out['to_peri']),3),flush=True)
    q=pd.DataFrame(rows)
    q.to_csv(OUT/'orbit_geometry.csv',index=False)
    print(q.round(3).to_string(index=False))
if __name__=='__main__':run()

