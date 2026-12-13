"""Activity diagnostics at the fixed candidate period and neighboring frequencies.
Classical periodogram tail areas are for comparison only. Serial dependence,
indicator selection and underestimated errors preclude an activity veto by p value.
"""
import numpy as np,pandas as pd
from hip_rv import data,OUT,FR
from hip_hires_align import HD,meta,fwidth,metadata
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time,TimeDelta
from astropy.utils import iers
from astropy import units as u
from scipy.stats import f as fdist, t as student
from functools import lru_cache
from astropy.io import fits
iers.conf.auto_download=False
P=40.75339437135;E=4275.91425278
@lru_cache(None)
def hkgeometry():
    cat=meta()
    d=data()
    a=d[d.I==0].copy()
    assert len(cat)==len(a) and (a.date.values==cat.date_obs.str[:10].values).all()
    pos=SkyCoord(26.20942*u.deg,-18.40120*u.deg)
    site=EarthLocation.from_geodetic(-155.4783*u.deg,19.826*u.deg,4145.*u.m)
    bjd=Time(a.t.values+2457000.,format='jd',scale='tdb',location=site)
    t=bjd
    for _ in range(2):t=bjd-t.light_travel_time(pos)
    vel=pos.radial_velocity_correction(obstime=t).to_value(u.km/u.s)
    p=Time(pd.to_datetime(cat.utdatetime,format='mixed').to_numpy(),scale='utc')+TimeDelta(cat.exptime.values/2,format='sec')
    delta=(t-p).to_value(u.s)
    k=pd.DataFrame(dict(t=a.t.values,berv=vel,air=cat.airmass.values,deck=(cat.deckname=='B5').astype(int),timediff=delta,
                file=cat.koaid.values,program=cat.progid.values))
    from hip_specvel import ESODIR
    m=metadata()
    air=[]
    for r in m.itertuples():
        h=fits.getheader(ESODIR/f'ESPRESSO_{r.idx:02d}_s1d.fits')
        air.append(h.get('ESO TEL'+r.unit[-1]+' AIRM START',np.nan))
    l=pd.DataFrame(dict(t=m.dace_t,berv=m.berv,air=air,deck=0,timediff=m.dvtime,file=m.idx,program=m.unit))
    z=pd.concat([k,l],ignore_index=True)
    z.to_csv(HD/'geometry.csv',index=False)
    return z
def amps(t,y,X,period):
    # Simultaneous fit of both quadratures to nuisance-projected measurements.
    A=np.linalg.qr(X,mode='reduced')[0]
    pr=lambda z:z-A@(A.T@z)
    phase=(t[:,None]-E)*(2.*np.pi/period)
    v=pr(y);s=pr(-np.sin(phase));c=pr(np.cos(phase))
    ss=(s*s).sum(0);cc=(c*c).sum(0);sc=(s*c).sum(0);sy=v@s;cy=v@c
    det=ss*cc-sc*sc
    b=(sy*cc-cy*sc)/det;g=(cy*ss-sy*sc)/det
    dchi=b*sy+g*cy
    frac=dchi/(v@v)
    df=len(y)-A.shape[1]-2
    noise=(v@v-dchi)/df
    z=sy/np.sqrt(ss)/np.sqrt((v@v-sy*sy/ss)/(df+1))
    return pd.DataFrame(dict(period=period,power=frac,p_local=fdist.sf(.5*df*frac/(1.-frac),2,df),phase_z=z,phase_p=2.*student.sf(abs(z),df+1),
            in_phase=b,quad=g,sig=np.sqrt(noise*cc/det),qsig=np.sqrt(noise*ss/det),n=len(y),dof=df))
def stats(a,tag):
    keys=['HK','HK2','K_V','H_R','A06','A16','alt_HK','shk','shk20','ha','fwhm','bis']
    rec=[];scan=[]
    for inst,g in a.groupby('inst'):
        for col in keys:
            orig=g.dropna(subset=[col])
            if len(orig)<15:continue
            for cut in ['robust','all']:
                s=orig.copy()
                if cut=='robust':
                    y=s[col]
                    s=s[abs(y-y.median())<4.5*fwidth(y.values)]
                if len(s)<12:continue
                t=s.t.values;y=s[col].values
                B=s.berv.values/30.
                ann=t*(2.*np.pi/365.25)
                T=np.c_[np.ones(len(t)),np.sin(ann),np.cos(ann),np.sin(ann*2.),np.cos(ann*2.)]
                W=np.c_[np.ones(len(t)),(t-t.mean())/365.,B,B*B,s.err.values]
                if (s.air.notna()).all():W=np.c_[W,s.air]
                if s.deck_flag.nunique()>1:W=np.c_[W,s.deck_flag]
                for nm,x in [('basic',T[:,:1]),('year',T),('state',W)]:
                    if len(s)-x.shape[1]<7:continue
                    per=np.r_[P,FR['b'][0],FR['c'][0],FR['s'][0],26.06,122.]
                    if cut=='robust' and nm in ['basic','state']:per=np.r_[per,1./np.linspace(.010,.100,2501)]
                    z=amps(t,y,x,per)
                    z['base']=nm;z['cut']=cut;z['col']=col;z['inst']=inst;z['case']=tag
                    z['Rerr']=s.err.corr(s[col])
                    z['scatter']=fwidth(s[col].values)
                    s0=z.iloc[:6].copy()
                    if len(z)>6:
                        j=z.iloc[6:].power.idxmax()
                        s0['peak_period']=z.loc[j].period;s0['peak_power']=z.loc[j].power
                        scan.append(z.iloc[6:])
                    rec.append(s0)
    return pd.concat(rec,ignore_index=True),pd.concat(scan,ignore_index=True)
def run():
    info=hkgeometry()
    print('max time difference',abs(info.timediff).max(),'seconds, median',np.median(abs(info.timediff)))
    print(info[abs(info.timediff)>220.].head(6).to_string(index=False))
    v=pd.read_csv(HD/'activity.csv').query("inst=='ESPRESSO'")
    inp=[];draw=[]
    for suffix in ['','_outer','_wide']:
        k=pd.read_csv(HD/f'activity_raw{suffix}.csv').query("inst=='HIRES'")
        z=pd.concat([k,v],ignore_index=True) if not suffix else k
        a=z.merge(info.rename(columns={'deck':'deck_flag'}),on='t',how='left')
        assert a.berv.notna().all()
        s,e=stats(a,'raw'+suffix);inp.append(s);draw.append(e)
        if suffix=='':a.to_csv(HD/'joint_indicators.csv',index=False)
    b=pd.concat(inp,ignore_index=True);b.to_csv(HD/'indicators.csv',index=False)
    pd.concat(draw,ignore_index=True).to_parquet(HD/'indicators_scan.parquet',index=False)
    ctrl=b[(b.period==P)&(b.cut=='robust')&(b.case=='raw')&(b.inst=='HIRES')&(b.base!='year')]
    print(ctrl[['col','base','n','power','p_local','phase_z','in_phase','quad','sig','peak_period','Rerr']].round(5).to_string(index=False))
    rows=[]
    for name in ['raw','eso']:
        prefix='activity_raw' if name=='raw' else 'activity'
        z=pd.read_csv(HD/(prefix+'.csv'));u=pd.read_csv(HD/(prefix+'_inj.csv'))
        q=(z.inst==('HIRES' if name=='raw' else 'ESPRESSO'))
        for k in ['HK','HK2','A06','A16']:
            r=(u[k][q]/z[k][q]-1.)*100.
            rows.append(dict(source=name,key=k,n=r.count(),med=r.median(),low=r.quantile(.05),high=r.quantile(.95)))
    h=pd.DataFrame(rows);h.to_csv(HD/'indicator_inj.csv',index=False)
    print(h.round(4).to_string(index=False))
if __name__=='__main__':run()
