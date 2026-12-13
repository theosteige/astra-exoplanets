"""Retrieve TRICERATOPS native inputs for screened stars. No light-curve data."""
import hip_val_catalogs as h
from pathlib import Path
import sys,json,traceback
from astropy.coordinates import SkyCoord
import astropy.units as u
def run(tic):
    f=next((Path('data/lc')/str(tic)).glob('*.json'))
    v=json.loads(f.read_bytes());h.HIP=tic
    h.RA=v['RA_OBJ'];h.DEC=v['DEC_OBJ']
    h.V=Path('data/validation')/str(tic)
    h.V.mkdir(parents=True,exist_ok=True)
    if not (h.V/'tic.ecsv').exists():
        q=h.Catalogs.query_region(SkyCoord(h.RA,h.DEC,unit='deg'),radius=.067*u.deg,catalog='TIC')
        flag=q['ID'].astype(str)==str(tic)
        if not flag.sum()==1:raise ValueError(('tic',tic,len(q),flag.sum()))
        if not flag[0]:
            import numpy as np
            q=q[np.argsort(~flag,kind='stable')]
        q.write(h.V/'tic.ecsv',format='ascii.ecsv')
    h.run()
if __name__=='__main__':
    for t in sys.argv[1:]:
        try:run(int(t))
        except Exception as e:traceback.print_exc(limit=3)

