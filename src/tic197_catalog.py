"""Sky Patrol v3, ESA, MAST, ESO and Simbad public follow-up for the pair."""
from tic197_scene import *
from httpdata import document
from urllib.parse import urlencode
from astropy.coordinates import SkyCoord
import hip_skypatrol as sp
import gaia
sky='326.8193,-40.56763'
sp.LOC=DATA/'sky'
sp.LOC.mkdir(exist_ok=True)
DEST=OUT/'sky'
DEST.mkdir(exist_ok=True)
def tap(url,q,key):
    u=url+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    v=document(u,DATA/(key+'.csv'),lambda b:len(b)>2 and not b.startswith(b'<'))
    t=pd.read_csv(io.BytesIO(v))
    print(key,len(t),v[:180],flush=True)
    return t
def sim():
    return tap('https://simbad.cfa.harvard.edu/simbad/sim-tap/sync',
      "SELECT main_id, ra, dec, otype, nbref, ids FROM basic JOIN ids ON oid=ids.oidref WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',"+sky+",0.010))",'simbad')
def eso():
    return tap('https://archive.eso.org/tap_obs/sync',
     "SELECT TOP 1000 instrument_name,target_name,t_min,dataproduct_type,obs_id,obs_collection,obs_release_date,calib_level,access_url FROM ivoa.ObsCore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',"+sky+",0.00834)) AND dataproduct_type='spectrum'",'eso')
def emds():
    return tap('https://emds.esac.esa.int/service/tap/sync',
     "SELECT TOP 500 obs_collection,obs_id,s_ra,s_dec,t_min,t_max,target_name FROM ivoa.ObsCore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',"+sky+",0.28))",'emds')
def gaiaflags():
    for k in ['all_source_flags','rvs_two_body_orbit','rv_combined_orbital_solutions','nss_multiplicity','nss_two_body_orbit_supp']:
        try:
            v=gaia.query(f'SELECT TOP 40 * FROM gaiadr4.{k} WHERE source_id in ({AID},{BID})',f'{TIC}_{k}')
            print(k,len(v),flush=True)
        except Exception as ex:print('error',k,str(ex)[:180],flush=True)
def fast():
    for s in (28,68,95,105,106):
        name=f'tesscurl_sector_{s}_fast-lc.sh'
        u='https://archive.stsci.edu/missions/tess/download_scripts/sector/'+name
        v=document(u,DATA/(name+'.gz'),lambda b:b'curl' in b,gz=True)
        print(name,[x for x in v.decode().splitlines() if str(TIC) in x or str(NEAR) in x],flush=True)
def get(url,key,**params):
    if not (sp.LOC/(key+'.json')).exists():
        guard();time.sleep(2.55)
    return sp.get(url,key,**params)
def info(tag,types=('gaia','epoch','star','lc')):
    gid={'A':AID,'B':BID}[tag]
    x=get('stars/gaia/dr4/'+gid,tag+'_match')
    print(tag,str(x)[:410],flush=True)
    assert str(x['source_id'])==gid
    for j,row in enumerate(x['matches']):
        path='stars/'+str(row['star_id'])
        for k,u in [('gaia','/gaia'),('epoch','/gaia/photometry'),('star',''),('lc','/lc'),('xp','/gaia/xp-epochs')]:
            if k not in types:continue
            key=f'{tag}{j}_{k}'
            params={'lc':dict(format='json'),'xp':dict(calibrated=1)}.get(k,{})
            try:
                d=get(path+u,key,**params)
                if k in ('gaia','epoch','xp'):assert str(d['source_id'])==gid
                print(key,str(d)[:86],flush=True)
            except Exception as ex:print('failed',key,repr(ex)[:140],flush=True)
def asas():
    for k in ['A','B']:info(k)
    v=get('tess/cone','tess_cone',ra=326.818,dec=-40.568,radius=12.)
    for j,row in enumerate(v['sources']):
        print('ffi',j,str(row)[:320],flush=True)
        x=get('tess/sources/'+row['source_id']+'/lc','tess'+str(j),format='json',quality='all')
        assert x['release_id']==v['release_id']
def cross():
    a=pd.read_csv('results/known.csv')
    x=pd.read_csv('results/external.csv')
    ev=pd.read_parquet('data/index/events.parquet')
    c=pd.concat([pd.DataFrame(dict(tic=b.tic,p=b.pl_orbper,epoch=b.t0,name=b[k])) for b,k in ((a,'pl_name'),(x,'source'))]+[
        pd.DataFrame(dict(tic=ev.tic,p=ev.period,epoch=ev.time0bt,name=ev.table)),
        pd.DataFrame(dict(tic=ev.tic,p=ev.tcet_period,epoch=ev.tcet_time0bt,name='trigger_'+ev.table))],ignore_index=True)
    c=c.dropna(subset=['p','epoch']);c=c[c.p>.10].copy()
    c['ratio']=P/c.p;c['n']=np.rint(c.ratio);c['err']=abs(c.n*c.p-P)
    x0=np.stack([delta(E+ALL[s]*P,c.p,c.epoch) for s in SECS])
    c['rms']=np.mean(x0*x0,axis=0)**.5;c['matches']=(np.abs(x0)<.09).sum(0)
    ids=set(catalogue().id.dropna().astype(int))
    u=c[((c.n.between(1,16))&(c.err<.035)&(abs(x0[0,:])<.40))|(abs(c.p-2*P)<.05)|(abs(c.p-P)<.1)|((c.matches>=4)&(c.p>2.))|c.tic.isin(ids)].copy()
    t=pd.read_parquet('data/index/coordinates.parquet',columns=['tic','ra','dec'])
    u=u.merge(t[t.tic.isin(u.tic)].drop_duplicates('tic'),how='left',on='tic')
    u['sep_deg']=SkyCoord(326.8193,-40.56763,unit='deg').separation(SkyCoord(u.ra.to_numpy(),u.dec.to_numpy(),unit='deg')).deg
    u=u.sort_values('rms')
    u.to_csv(DEST/'period_crossmatch.csv',index=False)
    print('catalogue',len(c),'near',len(u),'in field',u.tic.isin(ids).sum(),'all5 long',((u.matches==5)&(u.p>2.)).sum())
    print(u[['tic','p','rms','matches','sep_deg']].head().round(4).to_string(index=False))
if __name__=='__main__':
    jobs={f.__name__:f for f in [sim,eso,emds,gaiaflags,fast,asas,cross]}
    print('failed',parallel(lambda k:jobs[k](),sys.argv[1:] or list(jobs),2))
