"""WT 813 candidate linear transit predictions and visibility, no bookings."""
from tic197_fit import *
from hip_windows import SkyCoord,Time,EarthLocation,u,GCRS,get_body,get_sun,CENTER,readable,SITE,visibility
from scipy.special import softmax
FOLLOW=OUT/'followup';FOLLOW.mkdir(exist_ok=True)
@lru_cache(None)
def host():
    a=pd.read_csv('data/gaia/dr4_197591675_125.csv.gz').nsmallest(1,'phot_g_mean_mag').iloc[0]
    assert int(a.source_id)==6584427753758592640
    q=SkyCoord(a.ra*u.deg,a.dec*u.deg,distance=(1000./a.parallax)*u.pc,
        pm_ra_cosdec=a.pmra*u.mas/u.yr,pm_dec=a.pmdec*u.mas/u.yr,radial_velocity=a.radial_velocity*u.km/u.s,
        obstime=Time(a.ref_epoch,format='jyear',scale='tcb'))
    q=q.apply_space_motion(new_obstime=Time(2027.5,format='jyear'))
    return SkyCoord(q.ra,q.dec)
def utc(bjd):
    b=Time(bjd,format='jd',scale='tdb',location=CENTER);t=b
    for j in range(3):t=b-t.light_travel_time(host(),kind='barycentric')
    assert np.max(np.abs((t.tdb+t.light_travel_time(host())-b).sec))<.0001
    return t.utc
def pointings():
    import tess_stars2px as tp
    x=tp.tess_stars2px_function_entry(197591675,host().ra.deg,host().dec.deg)
    p=pd.DataFrame({k:j for k,j in zip(['sec','cam','ccd','col','row'],x[3:8])})
    p.to_csv(FOLLOW/'tess_pointings.csv',index=False)
    (FOLLOW/'tess_context.json').write_text(json.dumps(dict(supported=[int(n) for n in x[8].sectors if n<=tp.max_sector],
        maximum_official=int(tp.max_sector),ra_deg=host().ra.deg,dec_deg=host().dec.deg,on_detector=p.sec.to_list(),model='tess-point 0.9.5.post1'),indent=1))
    print('TESS crossing sectors',p.sec.to_list(),tp.max_sector)
def ephem(tag='main-emp',ns=range(74,97)):
    s=readfit(tag);w=softmax(s.logwt.values)
    rows=[]
    for n in ns:
        t=s.epoch.values+n*s.period.values
        item=dict(n=n)
        for name,x in [('mid',t),('t1',t-s.dur.values/48.),('t4',t+s.dur.values/48.)]:
            j=np.argsort(x)
            lo,a,b,c,hi=np.interp([.025,.16,.5,.84,.975],np.cumsum(w[j])-.5*w[j],x[j])
            item.update({name+'_bjd':b+2457000.,name+'_lo68_min':(b-a)*1440,name+'_hi68_min':(c-b)*1440,name+'_low95':lo+2457000.,name+'_high95':hi+2457000.})
        # Allow 60 minutes on each side of the 95% interval for contact times.
        # Does not cover unknown future TTVs or a mistaken period.
        item['start_bjd']=item['t1_low95']-1./24.
        item['end_bjd']=item['t4_high95']+1./24.
        rows.append(item)
    z=pd.DataFrame(rows)
    for name in ['mid','t1','t4','start','end']:
        t=utc(z[name+'_bjd'].values)
        z[name+'_utc']=readable(t)
        if name=='mid':
            z['utc_jd']=t.jd;z['ltt_sec']=t.light_travel_time(host()).sec
            star=host().transform_to(GCRS(obstime=t))
            moon=get_body('moon',t);sun=get_sun(t)
            z['sun_sep_deg']=star.separation(sun).deg;z['moon_sep_deg']=star.separation(moon).deg
            z['moon_approx_fraction']=(1.-np.cos(moon.separation(sun).radian))/2.
    z['case']=tag
    z.to_csv(FOLLOW/f'windows_{tag}.csv',index=False)
    return z
def report():
    pointings();SITE.to_csv(FOLLOW/'sites.csv',index=False)
    z=ephem()
    print(z[z.n.between(77,85)][['n','t1_utc','mid_utc','t4_utc','mid_lo68_min','mid_hi68_min','sun_sep_deg','moon_sep_deg','start_utc','end_utc']].round(2).to_string(index=False),flush=True)
    for tag in ['main','main-emp-B','main-circ','opt-emp','rapid-emp','main-short','main-split']:
        if files(tag):ephem(tag)
    future=z[z.n>=77].reset_index(drop=True)
    f=visibility(future,steps=2,source=host())
    extra=z[['n','start_utc','end_utc','mid_bjd','start_bjd','end_bjd']]
    f=f.merge(extra,on='n')
    for tag in ['use','dark']:
        f[tag+'_plan']=(f[tag+'_from_min']<=(f.start_bjd-f.mid_bjd)*1440.)&(f[tag+'_to_min']>=(f.end_bjd-f.mid_bjd)*1440.)
    f.to_csv(FOLLOW/'geometry.csv',index=False)
    print(f[(f.n<=87)&(f.use_transit_hr>.12)][['n','site','alt_t1','alt_t4','dark_transit_hr','use_transit_hr','dark_both','use_both','use_plan','use_from_utc','use_to_utc']].round(2).to_string(index=False))
if __name__=='__main__':report()
