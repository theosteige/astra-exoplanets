"""Use the DR4 commanded scan law to check possible Gaia phase coverage.
On-board detections are timing diagnostics only, not per-transit photometry.
"""
from hip_archive import *
from astropy.coordinates import get_body_barycentric
from astropy.constants import c
P40=40.75339422428479
E=4275.91435228279
def scan(i):
    z=f'fov{i}'
    sql=f"""SELECT TOP 10000 jd_time,obmt_time,bjd_{z},ra_{z},dec_{z},scan_angle_{z} FROM gaiadr4.commanded_scan_law
    WHERE 1=CONTAINS(POINT('ICRS',ra_{z},dec_{z}),CIRCLE('ICRS',{RA},{DEC},0.78))"""
    x=query(' '.join(sql.split()),'hip_scan_'+z).sort_values('jd_time')
    assert len(x)<10000
    print('scans',z,len(x),flush=True)
    return x
def times(i):
    a=scan(i);z=f'fov{i}'
    t=a['bjd_'+z].values
    x=(a['ra_'+z].values-RA)*np.cos(np.deg2rad(DEC));y=a['dec_'+z].values-DEC
    rows=[]
    for h in np.split(np.arange(len(a)),np.where(np.diff(t)>.05)[0]+1):
        if len(h)<3:continue
        # Local quadratic in squared separation. Accuracy of seconds is sufficient.
        y2=x[h]**2+y[h]**2
        q=t[h].mean();p,b,d=np.polyfit((t[h]-q)*86400,y2,2)
        v=q-b*.5/p/86400
        tm=Time(v+2455197.5,format='jd',scale='tcb').tdb.jd-2457000.
        sep=np.sqrt(max(0.,d-b*b*.25/p))
        cyc=round((tm-E)/P40)
        rows.append(dict(fov=i,btjd=tm,cycle=cyc,phase_hr=24*(tm-E-P40*cyc),cross_deg=sep,speed_deg_s=np.sqrt(p),n=len(h)))
    return pd.DataFrame(rows)
def onboard(a):
    sql="SELECT TOP 300 transit_id,g_mag,ra_low_precision,dec_low_precision FROM gaiadr4.onboard_detection_af_xp WHERE ra_low_precision BETWEEN 26.20875 AND 26.20965 AND dec_low_precision BETWEEN -18.4019 AND -18.4009"
    d=query(sql,'hip_onboard_box')
    tid=d.transit_id.values.astype('int64')
    obt=((tid>>17) & 0x000003FFFFFFFFFF)*204800.
    t=Time(2457023.75+((obt*1.e-9/21600.)-1717.6256)/4.,format='jd',scale='tcb')
    r=get_body_barycentric('earth',t).xyz
    n=SkyCoord(RA,DEC,unit='deg').cartesian.xyz
    btjd=t.tdb.jd-2457000.+((r.T@n)/c).to_value(u.day)
    d['time_approx']=btjd;d['mag_est']=21.-d.g_mag/64.
    d['phase_hr']=(btjd-E-P40*np.rint((btjd-E)/P40))*24
    d['near']=np.min(abs(btjd[:,None]-a.btjd.values[None,:]),axis=1)*86400.
    d.to_csv(REG/'gaia_onboard.csv',index=False)
    print('onboard',len(d),'bright',(d.mag_est<13).sum(),'obstime differences [sec]',d.near.quantile([.5,.9,.99]).values,'near any transit',d.phase_hr.abs().min(),flush=True)
    print(d[abs(d.phase_hr)<12].to_string(index=False),flush=True)
def main():
    a=pd.concat([times(1),times(2)],ignore_index=True).sort_values('btjd')
    print('n',len(a),'cross<=.37 deg',(a.cross_deg<.37).sum(),flush=True)
    a.to_csv(REG/'gaia_commanded.csv',index=False)
    print(a[abs(a.phase_hr)<14].round(4).to_string(index=False),flush=True)
    onboard(a)
if __name__=='__main__':main()

