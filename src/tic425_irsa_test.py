"""WISE and NEOWISE coverage at the TESS ephemeris. No inversion to a mass.

AllWISE multiepoch and cryogenic WISE share exposures. Use the former for
summary, plus the two NEOWISE single-source Gator queries. Time is MJD UTC
converted to BJD TDB at Earth, an adequate approximation for this test.
"""
from tic425_irsa import *
from scipy.stats import median_abs_deviation as medad
from tic425_joint import ensemble
def run():
    uses=[];a=ensemble('rotation')
    m=a.sample(3072,random_state=313934)
    for k,idx in [('gatora',0),('gatorb',135),('allwise',0),('allwise',135),('old',0),('old',135)]:
        r=sources().loc[idx];c=SkyCoord(r.ra,r.dec,unit='deg')
        frame=pd.read_csv(DATA/(k+'.csv.gz'),dtype={'moon_masked':str,'cc_flags':str,'ph_qual':str})
        pos=SkyCoord(frame.ra,frame.dec,unit='deg')
        frame['sep']=pos.separation(c).arcsec
        v=frame[frame.sep<4.].copy()
        if not len(v):continue
        date=Time(v.mjd.to_numpy(),format='mjd',scale='utc',location=EarthLocation.from_geocentric(0,0,0,unit='m'))
        bt=date.tdb.jd-2457000.+date.light_travel_time(c).to_value('day')
        per=m.period0.to_numpy();epoch=m.epoch0.to_numpy()
        t=bt[:,None]
        offset=((t-epoch+.5*per)%per-.5*per)*24.
        v['p_in']=(abs(offset)<.5*m.hours0.to_numpy()).mean(1)
        v['dt']=np.median(offset,axis=1)
        v['bt']=bt
        v['star']=idx;v['survey']=k
        for band in ['w1','w2']:
            tail='_ep'if k=='allwise'else''
            v[band]=v[band+'mpro'+tail];v[band+'e']=v[band+'sigmpro'+tail]
            ok=v[band+'e'].between(.001,.15)&np.isfinite(v[band])
            if k!='allwise':ok&=(v.cc_flags.str[int(band[-1])-1]=='0')&v.ph_qual.str[int(band[-1])-1].isin(['A','B'])
            if k.startswith('gator'):ok&=(v.qual_frame>0)&(v.moon_masked.str[int(band[-1])-1]=='0')
            v[band+'ok']=ok
            # Subtract the baseline within the same visit block (±2.5 days).
            # Near-epoch observations may share calibration errors.
            bg=(abs(v.dt)>3.)&ok
            local=np.array([v.loc[bg&(abs(v.bt-b)<2.5),band].median()for b in bt])
            y=1.-10.**(-.4*(v[band]-local))
            v[band+'loss']=y
            v[band+'noise']=medad(y[bg].dropna(),scale='normal')
        uses.append(v)
    z=pd.concat(uses,ignore_index=True)
    z.to_csv(P/'infrared.csv',index=False)
    print(z.groupby(['star','survey']).agg(rows=('dt','size'),nin=('p_in','sum'),w1ok=('w1ok','sum'),w2ok=('w2ok','sum')).round(3).to_string())
    print(z.query('p_in>0.005')[['star','survey','bt','dt','p_in','w1ok','w1loss','w1noise','w2ok','w2loss','w2noise']].round(4).to_string(index=False))
    x=z[z.survey.isin(['gatora','gatorb'])].pivot_table(index='mjd',columns='star',values=['w1','w2','w1ok','w2ok','p_in','dt'],aggfunc='first')
    rows=[]
    for band in ['w1','w2']:
        good=(x[band+'ok']==True).all(axis=1)
        y=1.-10.**(-.4*(x[band][135]-x[band][0]))
        for idx in x.index[x.p_in[0]>.005]:
            view=good&(abs(x.index-idx)<2.5)&(abs(x.dt[0])>3.)
            ratio=(1.-y.loc[idx])/(1.-y[view].median())
            rows.append(dict(time=idx,band=band,good=good.loc[idx],n=sum(view),differential_B=1.-ratio,sigma=medad(y[view],scale='normal')))
    y=pd.DataFrame(rows);y.to_csv(P/'wise_B.csv',index=False)
    print(y.round(4).to_string(index=False))
if __name__=='__main__':run()
