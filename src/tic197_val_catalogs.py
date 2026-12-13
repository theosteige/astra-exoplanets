"""Rebuild TRICERATOPS 1.1.0 spatial tables in the validation environment.
Existing snapshots are never overwritten. Execute from the exoplanet directory.
"""
from pathlib import Path
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.table import Table
from astroquery.mast import Catalogs
from triceratops import triceratops as tr
from contextlib import chdir
import pandas as pd,hashlib,json
V=Path('data/validation/wt813')
V.mkdir(exist_ok=True,parents=True)
HIP=197591675
RA,DEC=326.819295,-40.567630
def run():
    with chdir(V):
        p=Path('tic.ecsv')
        if not p.exists():
            q=Catalogs.query_region(SkyCoord(RA,DEC,unit='deg'),radius=.067*u.deg,catalog='TIC')
            assert int(q['ID'][0])==HIP
            q.write(p,format='ascii.ecsv')
        g=Path(str(HIP)+'_gaia_background.csv')
        if not g.exists():
            out=tr.query_gaia_background(RA,DEC,HIP)
            assert out and Path(out)==g
        info=dict(tic=HIP,ra_deg=RA,dec_deg=DEC,tic_radius_deg=.067,gaia_area_sq_deg=.1,gaia_maglimit=21.,
                  rows_tic=len(Table.read(p)),rows_background=len(pd.read_csv(g)),
                  sha256={v.name:hashlib.sha256(v.read_bytes()).hexdigest() for v in [p,g]})
        assert int(Table.read(p)['ID'][0])==HIP
        Path('catalogue_summary.json').write_text(json.dumps(info,indent=2))
        print(json.dumps(info,indent=2))
if __name__=='__main__':run()
