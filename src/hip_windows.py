"""Transit windows and observing geometry for HIP 8152. No observation is scheduled.
Times are geocentric UTC (topocentric change <0.03 s). Use the BJD_TDB times for science.
"""
from hip_chain import load,OUT
from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun,get_body,GCRS
from astropy.time import Time,TimeDelta
from astropy.utils import iers
from astropy import units as u
from astropy.constants import R_earth
from functools import lru_cache
from pathlib import Path
import json,sys,numpy as np,pandas as pd,warnings
iers.conf.auto_download=False
iers.conf.iers_degraded_accuracy='warn'
CENTER=EarthLocation.from_geocentric(0.,0.,0.,u.m)
FOLLOW=OUT/'followup'
FOLLOW.mkdir(exist_ok=True)
LCO='https://lco.global/observatory/sites/'
SITES=[
    ('Siding Spring','Australia',-31.2733,149.071,1116,LCO),
    ('Sutherland','South Africa',-32.38,20.81,1760,LCO),
    ('Cerro Tololo','Chile',-30.1674,-70.8048,2198,LCO),
    ('Teide','Spain',28.3,-16.50972,2330,LCO),
    ('Haleakala','United States',20.7075,-156.256,3055,LCO),
    ('McDonald','United States',30.67,-104.02,2070,LCO),
    ('Paranal','Chile',-24.667,-70.417,2635,'https://www.eso.org/sci/facilities/paranal/astroclimate/site.html'),
    ('Perth (PEST)','Australia',-31.9667,115.7833,24,'https://pestobservatory.com/original-observatory-technical-description/'),
    ('Les Makes','Réunion, France',-21.19928,55.40958,972,'https://www.aanda.org/articles/aa/pdf/2022/03/aa41443-21.pdf#page=52'),
    ('Doi Inthanon','Thailand',18.573725,98.48224,2457,'https://www.narit.or.th/en/observatory/thai-national-observatory'),
    ('Devasthal','India',29.3611,79.6844,2424,'https://aries.res.in/node/1387'),
    ('Wise','Israel',30.59583,34.76333,875,LCO)]
SITE=pd.DataFrame(SITES,columns=['site','country','lat','lon','elev_m','reference'])
@lru_cache(None)
def target():
    a=pd.read_csv('data/gaia/dr4_164767175_125.csv.gz').sort_values('phot_g_mean_mag').iloc[0]
    assert int(a.source_id)==5140454049422547200
    q=SkyCoord(a.ra*u.deg,a.dec*u.deg,distance=(1000./a.parallax)*u.pc,
        pm_ra_cosdec=a.pmra*u.mas/u.yr,pm_dec=a.pmdec*u.mas/u.yr,radial_velocity=a.radial_velocity*u.km/u.s,
        obstime=Time(a.ref_epoch,format='jyear',scale='tcb'))
    q=q.apply_space_motion(new_obstime=Time(2027.5,format='jyear'))
    return SkyCoord(q.ra,q.dec)
def utc(bjd):
    b=Time(bjd,format='jd',scale='tdb',location=CENTER)
    t=b
    for j in range(3):t=b-t.light_travel_time(target(),kind='barycentric')
    assert np.max(np.abs((t.tdb+t.light_travel_time(target())-b).sec))<.0001
    return t.utc
def readable(t):
    v=t.utc.copy();v.precision=0
    return v.iso
def ephem(case='hybrid_gp_high',ns=range(-71,22)):
    s=load(case);assert len(s)>2000
    tv=pd.read_csv(OUT/'dynamics'/'timing_predictions.csv')
    ns=np.array([j for j in ns if j>=2 or j in [-71,-53,-8,0,1]])
    tab=[]
    for n in ns:
        t=s.t0.values+n*s.p.values
        item=dict(n=n)
        for name,x in [('mid',t),('t1',t-.5*s.dur.values),('t4',t+.5*s.dur.values)]:
            lo,a,b,c,hi=np.quantile(x,[.025,.16,.5,.84,.975])
            item.update({name+'_bjd':b+2457000.,name+'_lo68_min':(b-a)*1440,name+'_hi68_min':(c-b)*1440,name+'_low95':lo+2457000.,name+'_high95':hi+2457000.})
        tts=tv[tv.n==n]
        for key,j in [('circ',478301),('modest',478302),('inner',478303),('larger',478304)]:
            a=tts[tts.file=='dyn_'+str(j)].iloc[0]
            item.update({key+'_ttv_min':a.med,key+'_ttv_low_min':a.low,key+'_ttv_high_min':a.hi})
        # Planning envelope only. Separate extremes of contact posterior and dynamic timing.
        # Add one hour of baseline on both sides. Not a formal coverage probability.
        item['start_bjd']=item['t1_low95']+(min(0.,tts.low.min())-60.)/1440.
        item['end_bjd']=item['t4_high95']+(max(0.,tts.hi.max())+60.)/1440.
        item['margin_before_min']=(item['t1_bjd']-item['start_bjd'])*1440.
        item['margin_after_min']=(item['end_bjd']-item['t4_bjd'])*1440.
        for k,t0,p,d in [('b',1393.080052,10.751143,3.13),('c',1398.300838,19.60517,4.69),('short',1387.257601,5.83927697,3.1)]:
            tc=item['mid_bjd']-2457000.
            close=((t0-tc+p/2)%p-p/2)
            item[k+'_nearest_hr']=24.*close
            item[k+'_overlap']=bool((tc+close-d/48<item['end_bjd']-2457000.)&(tc+close+d/48>item['start_bjd']-2457000.))
        tab.append(item)
    z=pd.DataFrame(tab)
    for name in ['mid','t1','t4','start','end']:
        u0=utc(z[name+'_bjd'].values)
        z[name+'_utc']=readable(u0)
        if name=='mid':
            z['utc_jd']=u0.jd
            z['ltt_sec']=u0.light_travel_time(target()).sec
            q=target().transform_to(GCRS(obstime=u0))
            moon=get_body('moon',u0);sun=get_sun(u0)
            z['sun_sep_deg']=q.separation(sun).deg
            z['moon_sep_deg']=q.separation(moon).deg
            z['moon_approx_fraction']=(1.-np.cos(moon.separation(sun).radian))/2
    z['case']=case
    return z
def visibility(frame,steps=3,source=None):
    z=frame[frame.n>=3].reset_index(drop=True)
    x=np.arange(-7*60,7*60+.001,steps)
    jd=z.utc_jd.values[:,None]+x[None,:]/1440.
    times=Time(jd,format='jd',scale='utc')
    sun=get_sun(times)
    cur=target() if source is None else source
    rows=[]
    for st in SITE.itertuples():
        site=EarthLocation(lon=st.lon*u.deg,lat=st.lat*u.deg,height=st.elev_m*u.m)
        aa=AltAz(obstime=times,location=site,pressure=0.*u.hPa)
        staralt=cur.transform_to(aa).alt.deg
        sunalt=sun.transform_to(aa).alt.deg
        for k,r in z.iterrows():
            t1,t4=(r.t1_bjd-r.mid_bjd)*1440.,(r.t4_bjd-r.mid_bjd)*1440.
            sa,su=staralt[k],sunalt[k]
            item=dict(n=r.n,site=st.site,mid_utc=r.mid_utc,sun_sep_deg=r.sun_sep_deg,moon_sep_deg=r.moon_sep_deg)
            for lab,mt in [('t1',t1),('t4',t4),('mid',0.)]:
                item['alt_'+lab]=np.interp(mt,x,sa);item['sun_'+lab]=np.interp(mt,x,su)
            for lab,amin,smax in [('dark',30.,-18.),('use',25.,-12.)]:
                ok=(sa>amin)&(su<smax)
                item[lab+'_transit_hr']=np.sum(ok&(x>=t1)&(x<t4))*steps/60.
                item[lab+'_ingress']=ok[np.abs(x-t1)<=45].all()
                item[lab+'_egress']=ok[np.abs(x-t4)<=45].all()
                item[lab+'_both']=ok[(x>=t1-45)&(x<=t4+45)].all()
                ix=np.flatnonzero(ok)
                if len(ix):
                    parts=np.split(ix,np.flatnonzero(np.diff(ix)>1)+1)
                    chosen=max(parts,key=lambda a:np.sum((x[a]>=t1-45)&(x[a]<=t4+45))*1000.+len(a))
                    item[lab+'_from_min']=x[chosen[0]];item[lab+'_to_min']=x[chosen[-1]]
                    item[lab+'_from_utc']=readable(times[k,chosen[0]])
                    item[lab+'_to_utc']=readable(times[k,chosen[-1]])
            rows.append(item)
    return pd.DataFrame(rows)
def pointings():
    import tess_stars2px as tp
    x=tp.tess_stars2px_function_entry(164767175,26.209253,-18.401384)
    cols=['sec','cam','ccd','col','row']
    p=pd.DataFrame({k:j for k,j in zip(cols,x[3:8])})
    p.to_csv(FOLLOW/'tess_pointings.csv',index=False)
    info=x[8]
    sectors=sorted(set(map(int,info.sectors)))
    (FOLLOW/'tess_context.json').write_text(json.dumps(dict(supported=[n for n in sectors if n<=tp.max_sector],maximum_official=tp.max_sector,ra_deg=26.209253,dec_deg=-18.401384,on_detector=p.sec.to_list(),model='tess-point 0.9.5.post1'),indent=1))
    print('TESS crossing sectors',p.sec.to_list(),tp.max_sector)
def run(case='hybrid_gp_high'):
    z=ephem(case)
    z.to_csv(FOLLOW/f'windows_{case}.csv',index=False)
    SITE.to_csv(FOLLOW/'sites.csv',index=False)
    print(z[z.n.between(3,6)][['n','t1_utc','mid_utc','t4_utc','mid_lo68_min','mid_hi68_min','sun_sep_deg','moon_sep_deg','start_utc','end_utc','b_nearest_hr','c_nearest_hr','short_nearest_hr']].round(2).to_string(index=False),flush=True)
    pointings()
    v=visibility(z)
    v.to_csv(FOLLOW/f'geometry_{case}.csv',index=False)
    print(v[(v.n==3)&(v.use_transit_hr>0)][['site','alt_t1','sun_t1','alt_t4','sun_t4','dark_transit_hr','use_transit_hr','use_from_utc','use_to_utc']].round(2).to_string(index=False))
    print('full',v[v.use_both][['site','n','mid_utc','dark_both']].to_string(index=False)[:360])
if __name__=='__main__':run(*sys.argv[1:])

