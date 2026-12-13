"""TOI-2215 additional candidate linear transit predictions and visibility, no bookings."""
from tic425_joint import *
from hip_windows import SkyCoord,Time,EarthLocation,u,GCRS,get_body,get_sun,CENTER,readable,SITE,visibility
from scipy.special import softmax
FOLLOW=HOME/'followup';FOLLOW.mkdir(exist_ok=True)
@lru_cache(None)
def host():
    a=pd.read_csv('data/gaia/dr4_425561347_125.csv.gz').nsmallest(1,'phot_g_mean_mag').iloc[0]
    assert int(a.source_id)==6756796546685748864
    q=SkyCoord(a.ra*u.deg,a.dec*u.deg,distance=(1000./a.parallax)*u.pc,
        pm_ra_cosdec=a.pmra*u.mas/u.yr,pm_dec=a.pmdec*u.mas/u.yr,radial_velocity=a.radial_velocity*u.km/u.s,
        obstime=Time(a.ref_epoch,format='jyear',scale='tcb'))
    q=q.apply_space_motion(new_obstime=Time(2027.80,format='jyear'))
    return SkyCoord(q.ra,q.dec)
def utc(bjd):
    b=Time(bjd,format='jd',scale='tdb',location=CENTER);t=b
    for j in range(3):t=b-t.light_travel_time(host(),kind='barycentric')
    assert np.max(np.abs((t.tdb+t.light_travel_time(host())-b).sec))<.0001
    return t.utc
def pointings():
    import tess_stars2px as tp
    x=tp.tess_stars2px_function_entry(425561347,host().ra.deg,host().dec.deg)
    p=pd.DataFrame({k:j for k,j in zip(['sec','cam','ccd','col','row'],x[3:8])})
    p.to_csv(FOLLOW/'tess_pointings.csv',index=False)
    (FOLLOW/'tess_context.json').write_text(json.dumps(dict(supported=[int(n) for n in x[8].sectors if n<=tp.max_sector],
        maximum_official=int(tp.max_sector),ra_deg=host().ra.deg,dec_deg=host().dec.deg,on_detector=p.sec.to_list(),model='tess-point 0.9.5.post1'),indent=1))
    print('TESS crossing sectors',p.sec.to_list(),tp.max_sector)
def ephem(tag='rotation',ns=range(166,221)):
    s=ensemble(tag);w=np.ones(len(s))/len(s)
    rows=[]
    for n in ns:
        t=s.epoch0.values+n*s.period0.values
        item=dict(n=n)
        for name,x in [('mid',t),('t1',t-s.hours0.values/48.),('t4',t+s.hours0.values/48.)]:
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
    z['s116_scheduled_date']=z.mid_utc.astype(str).str[:10].between('2027-04-12','2027-05-10')
    for j in [1,2]:
        v=ensemble(tag)
        dt=v.epoch0.to_numpy()[:,None]+v.period0.to_numpy()[:,None]*z.n.to_numpy()
        u=v.period0.to_numpy()
        p=v['period'+str(j)].to_numpy()[:,None]
        c=((dt-v['epoch'+str(j)].to_numpy()[:,None]+p*.5)%p)-p*.5
        z['sep'+str(j)+'_hr']=np.median(c*24,axis=0)
        z['overlap'+str(j)]=np.mean(abs(c)*24<.5*(v['hours'+str(j)].to_numpy()[:,None]+v.hours0.to_numpy()[:,None]),axis=0)
    z.to_csv(FOLLOW/f'windows_{tag}.csv',index=False)
    return z
def report(tags):
    pointings()
    SITE.to_csv(FOLLOW/'sites.csv',index=False)
    a=ephem()
    b=visibility(a,steps=3,source=host())
    c=b.merge(a[['n','start_utc','end_utc','start_bjd','end_bjd','mid_bjd','overlap1','overlap2','s116_scheduled_date']],on='n')
    c['early_req']=(c.start_bjd-c.mid_bjd)*1440.
    c['late_req']=(c.end_bjd-c.mid_bjd)*1440.
    for k in ['dark','use']:
        c[k+'_full']=(c.early_req>c[k+'_from_min']+3.)&(c.late_req<c[k+'_to_min']-3.)
    c['prior_conflict']=np.maximum(c.overlap1,c.overlap2)>.03
    c.to_csv(FOLLOW/'visibility.csv',index=False)
    d=c[c.use_full&~c.prior_conflict].sort_values(['n','alt_mid'],ascending=[True,False])
    d.to_csv(FOLLOW/'complete.csv',index=False)
    print('complete',len(d),'strict',d.dark_full.sum())
    print(d[['n','site','mid_utc','alt_mid','sun_mid','moon_sep_deg','dark_full']].head(12).round(1).to_string(index=False),flush=True)
    print(a.loc[a.s116_scheduled_date,['n','mid_utc','start_utc','end_utc','sep1_hr','sep2_hr']].round(2).to_string(index=False),flush=True)
    print(c[c.s116_scheduled_date].sort_values('use_transit_hr',ascending=False)[['n','site','use_transit_hr','alt_mid','sun_mid','moon_sep_deg','use_full']].head(7).round(1).to_string(index=False))
    with (FOLLOW/'schedule_source.txt').open('w')as h:
        h.write('https://tess.mit.edu/observations/sector-116/\nMIT dates as of 2026-12-13. 2027 Apr 12 through May 10. Not an exposure guarantee.\n')
    for t in tags:
        if t!='rotation':ephem(t)
if __name__=='__main__':report(sys.argv[1:])

