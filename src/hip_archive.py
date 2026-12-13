"""Check high proper motion with historical survey plates and Gaia DR4 sources."""
from gaia import *
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import SkyCoord
from astropy import units as u
from urllib.parse import urlencode
from hip_other import GID
ARC=Path('data/hip8152/sky')
ARC.mkdir(parents=True,exist_ok=True)
REG=Path('results/hip8152/sky')
REG.mkdir(parents=True,exist_ok=True)
RA,DEC=26.2090,-18.40170
def getplate(survey):
    if survey.startswith('DSS'):
        base='https://archive.eso.org/dss/dss/image?'
        params={'ra':RA,'dec':DEC,'equinox':'J2000','x':15,'y':15,'Sky-Survey':survey,'mime-type':'download-fits'}
    else:
        base='https://archive.stsci.edu/cgi-bin/dss_search?'
        params=dict(v=survey,r=RA,d=DEC,e='J2000',h=15,w=15,f='fits',c='none')
    url=base+urlencode(params)
    buf=document(url,ARC/f'{survey}.fits',lambda b:b[:6]==b'SIMPLE' and len(b)%2880==0)
    with fits.open(io.BytesIO(buf)) as h:
        a=h[0].header
        print(survey,len(buf),h[0].data.shape,[(k,a.get(k)) for k in ['DATE-OBS','MJD-OBS','EPOCH','PLATEID','PLATEID1','PLATENUM','BANDPASS','FILTER','OBJCTRA','DSSCORR']],flush=True)
def wide():
    a=cone(RA,DEC,670,'hip_sky',4)
    print('Gaia cone',len(a),flush=True)
def dr4(q):
    where=f'cf_source_id={GID} OR sea_source_id={GID}' if q=='crowded_field_source_environment_match' else f'source_id={GID}'
    sql=f'SELECT TOP 1000 * FROM gaiadr4.{q} WHERE '+where
    x=query(sql,'hip_ex_'+q)
    print(q,len(x),','.join(x.columns[:6]),flush=True)
def extended():
    sql=f"SELECT TOP 2000 * FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA:.9f},{DEC:.9f},0.04))"
    x=query(sql,'hip_unrestricted')
    print('complete field',len(x),flush=True)
def main():
    work=[lambda:getplate('poss1_red'),lambda:getplate('poss1_blue'),lambda:getplate('DSS1'),lambda:getplate('poss2ukstu_red'),lambda:getplate('poss2ukstu_ir'),wide,extended]
    for x in ['all_source_astrometry','all_source_rvs','all_source_photometry','crowded_field_source_environment_match','ap_xp','ap_rvs','spurious_signal']:
        work.append(lambda x=x:dr4(x))
    print(parallel(lambda fn:fn(),work,2))
if __name__=='__main__':main()

