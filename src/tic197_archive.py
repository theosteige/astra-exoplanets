"""Historical imaging and Gaia data products around WT 813."""
from hip_archive import *
import hip_archive as old
from astropy.coordinates import SkyCoord
from urllib.parse import urlencode
from contextlib import suppress
import re
RA,DEC=326.819295,-40.567630
AID=6584427753758592640;BID=6584427758054911104
ARC=Path('data/sparse/197591675/plates')
REG=Path('results/tic197591675/plates')
for p in (ARC,REG):p.mkdir(parents=True,exist_ok=True)
def plate(survey):
    old.ARC=ARC;old.RA=RA;old.DEC=DEC
    old.getplate(survey)
def extra_gaia():
    queries={'scene':f"SELECT TOP 5000 source_id,ra,dec,ref_epoch,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},0.19))"}
    for k in ['all_source_astrometry','all_source_rvs','all_source_photometry','crowded_field_source_environment_match','ap_xp','ap_rvs','spurious_signal']:
        where=f'cf_source_id in ({AID},{BID}) OR sea_source_id in ({AID},{BID})' if k=='crowded_field_source_environment_match' else f'source_id in ({AID},{BID})'
        queries[k]=f"SELECT TOP 600 * FROM gaiadr4.{k} WHERE {where}"
    for k,sql in queries.items():
        try:
            a=query(sql,f'197591675_{k}')
            print('gaia',k,len(a),len(a.columns),flush=True)
        except Exception as ex:print('failed',k,str(ex)[:105],flush=True)
def skymapper():
    base='https://api.skymapper.nci.org.au/public/siap/dr4/query?'
    u=base+urlencode(dict(POS=f'{RA},{DEC}',SIZE='.045',FORMAT='image/fits',RESPONSEFORMAT='CSV'))
    p=ARC/'skymapper_siap.csv'
    b=document(u,p,lambda b:len(b)>10 and b.startswith((b'image',b'Image',b'band',b'obs',b'filter',b'Object',b'frame')))
    print('sky',len(b),b[:270],flush=True)
def legacy():
    u='https://www.legacysurvey.org/viewer/fits-cutout?'+urlencode(dict(ra=RA,dec=DEC,layer='ls-dr10',pixscale=.262,size=256,bands='griz'))
    b=document(u,ARC/'deCam.fits',lambda b:b.startswith(b'SIMPLE'))
    a=fits.getdata(io.BytesIO(b))
    print('DECam',a.shape,np.nanmax(a,axis=(1,2)),flush=True)
def main():
    jobs={'gaia':extra_gaia,'sky':skymapper,'legacy':legacy}
    def work(k):
        if k in jobs:return jobs[k]()
        return plate(k)
    arg=sys.argv[1:]or ['gaia','legacy','DSS1','poss2ukstu_red','poss2ukstu_blue','poss2ukstu_ir','sky']
    print(parallel(work,arg,2))
if __name__=='__main__':main()
