"""Gaia neighbors, public imaging and source metadata."""
from toi2493_cut import *
import gaia
from astropy.coordinates import SkyCoord
from astropy import units as u
V=Path('data/validation/toi2493')
V.mkdir(exist_ok=True,parents=True)
def field():
    d=gaia.neighbors(TIC).copy()
    coords=SkyCoord(d.ra.to_numpy(),d.dec.to_numpy(),unit='deg')
    first=SkyCoord(*XY,unit='deg')
    east,north=first.spherical_offsets_to(coords)
    d['sep']=first.separation(coords).arcsec
    d['east']=east.arcsec
    d['north']=north.arcsec
    d=d.sort_values('sep').reset_index(drop=True)
    return d
def contrasts():
    e=exofop(TIC)
    for s in e['files']:
        if s['fext'] not in ['dat','pdf']:continue
        if s['fext']=='pdf' and s['ftype']!='Other' and 'plot.pdf' not in s['fname']:continue
        url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+s['fid']
        b=document(url,loc/s['fname'],lambda b:len(b)>100 and not b.startswith(b'<'))
        if s['fext']=='dat':
            print(s['fname'],b[:180],flush=True)
        else:print(s['fname'],len(b))
if __name__=='__main__':
    d=field()
    cols='source_id sep east north parallax parallax_error pmra pmdec phot_g_mean_mag phot_rp_mean_mag ruwe ipd_frac_multi_peak radial_velocity radial_velocity_error'.split()
    d[cols].to_csv(out/'field.csv',index=False)
    print(len(d),d[cols].head(2).T.to_string())
    contrasts()
