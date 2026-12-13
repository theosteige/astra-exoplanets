"""Link the host to public TCE/planet lists and test the 16.78-day sector 108 event pair."""
from hip_alias import *
from hip_other import P
from gaia import query
from bs4 import BeautifulSoup
import xml.etree.ElementTree as etree
from astropy.coordinates import SkyCoord
def dv():
    root=etree.parse(next(P.glob('*-s0108-s0108*_*dvr.xml')))
    fits=[{k.attrib['name']:float(k.attrib['value']) for k in v if 'name' in k.attrib} for v in root.iter() if v.tag.endswith("modelParameters")]
    a=pd.DataFrame(fits)
    a.to_csv(OUT/'dv108_models.csv',index=False)
    d=a.iloc[0]
    e=d.transitEpochBtjd;p=d.orbitalPeriodDays
    ephem=pd.read_csv(OUT/'chains/hybrid_gp_params.csv').set_index('par')['median']
    t0=ephem.t0+ephem.p
    print('pipeline t0, P',e,p,'event2',e+p,'first contact difference [min]',round(((e+p-d.transitDurationHours/48.)-(t0-ephem.hrs/48.))*1440,2))
    # Test the other predicted events given the official 2-transit best fit.
    q=loadref().copy();q.durh=d.transitDurationHours;q.k=.024;q.b=.12
    q.period=p;q.epoch=e
    rows=[]
    for sec in SEC:
        t=native(sec)['TIME']
        for j in range(int(np.ceil((np.nanmin(t)-e-.1)/p)),int(np.floor((np.nanmax(t)-e+.1)/p))+1):
            if j==0 or j==1:continue
            r=evaluate(sec,e+j*p,q,exclude=False)
            if r:rows.append(dict(cycle=j,**r))
    if rows:
        u=pd.DataFrame(rows);u.to_csv(OUT/'dv108_missing.csv',index=False)
        print(u[['sec','cycle','tc','depth','err','z']].round(2).to_string(index=False))
        print('combined',combine(u))
    return e,p
def tables():
    cat=pd.read_csv('results/known.csv')
    ex=pd.read_csv('results/external.csv')
    e=pd.read_parquet('data/index/events.parquet')
    e[e.tic==HIP].to_csv(OUT/'dv_events.csv',index=False)
    names=['tic','p','epoch','source']
    c=pd.concat([pd.DataFrame(dict(tic=cat.tic,p=cat.pl_orbper,epoch=cat.t0,source=cat.pl_name)),
        pd.DataFrame(dict(tic=ex.tic,p=ex.pl_orbper,epoch=ex.t0,source=ex.source)),
        pd.DataFrame(dict(tic=e.tic,p=e.period,epoch=e.time0bt,source=e.table)),
        pd.DataFrame(dict(tic=e.tic,p=e.tcet_period,epoch=e.tcet_time0bt,source='trigger_'+e.table))],ignore_index=True).dropna(subset=['p','epoch'])
    c=c[c.p>.10].copy()
    anchor=4275.91435;per=40.753394
    first=anchor-53*per
    c['ratio']=per/c.p
    c['n']=np.rint(c.ratio)
    c['err_days']=abs(c.n*c.p-per)
    c['epoch_err']=abs(delta(anchor,c.p,c.epoch))
    c['rms_4d']=np.mean(np.stack([delta(anchor+n*per,c.p,c.epoch)**2 for n in [-53,-8,0,1]]),axis=0)**.5
    c['n_match']=np.sum(np.stack([abs(delta(anchor+n*per,c.p,c.epoch))<.13 for n in [-53,-8,0,1]]),axis=0)
    u=c[(c.n.between(1,12))&(c.err_days<.035)&(c.epoch_err<.4)|(abs(2*per-c.p)<.05)|(abs(per-c.p)<.1)|(c.n_match==4)&(c.p>2.)|(c.tic==HIP)]
    loc=pd.read_parquet('data/index/coordinates.parquet',columns=['tic','ra','dec'])
    loc=loc[loc.tic.isin(u.tic)].drop_duplicates('tic')
    u=u.merge(loc,how='left',on='tic')
    u['sep_deg']=SkyCoord(26.209253,-18.401384,unit='deg').separation(SkyCoord(u.ra.to_numpy(),u.dec.to_numpy(),unit='deg')).deg
    u=u.sort_values('rms_4d')
    u.to_csv(OUT/'period_crossmatch.csv',index=False)
    print('catalogues',len(c),'4 events',len(u[u.n_match==4]),'P +-0.1',len(u[(u.p-per).abs()<.1]))
    print(u[['tic','p','epoch','rms_4d','n_match','sep_deg']].head(6).round(5).to_string(index=False))
def neighbor():
    for rel in [4,3]:
        schema=f'gaiadr{rel}'
        cols='b.source_id,s.ra,s.dec,s.phot_g_mean_mag,b.frequency,b.frequency_error,b.reference_time,b.derived_primary_ecl_phase,b.derived_secondary_ecl_phase'
        q=f"SELECT TOP 4000 {cols} FROM {schema}.vari_eclipsing_binary AS b JOIN {schema}.gaia_source AS s ON b.source_id=s.source_id WHERE 1=CONTAINS(POINT('ICRS',s.ra,s.dec),CIRCLE('ICRS',26.209253,-18.401384,2.0))"
        try:
            a=query(q,'hip_EB2_dr'+str(rel))
            print('EB cone DR',rel,len(a))
            v=a.frequency.values*40.753394
            h=np.minimum(abs(v-np.rint(v)),abs(2.*v-1.))
            print(a.assign(P=1./a.frequency,err=h).sort_values('err')[['source_id','phot_g_mean_mag','P','err']].head(2))
        except Exception as e:print('Gaia EB cone',str(e)[:100])
    try:
        u='https://tessebs.villanova.edu/search_results?tic=164767175'
        h=document(u,P/'tess_eb_hip.html')
        t=BeautifulSoup(h,'html.parser')
        print('TESS EB',len(t.select('tr')),' '.join(t.stripped_strings)[-190:])
    except Exception as e:print(str(e)[:99])
if __name__=='__main__':
    dv();tables();neighbor()
