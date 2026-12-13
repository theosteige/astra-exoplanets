"""Export archive astrometry, catalog and mask definitions to replay calc_depths."""
from pathlib import Path
import pandas as pd,numpy as np,gzip,ast
T=425561347
C=Path('release/TOI-2215')
V=Path('data/validation')/str(T)
S=Path('data/focused')/str(T)
def export():
    d=C/'inputs/camera';d.mkdir(exist_ok=True)
    (d/'tic.ecsv.gz').write_bytes(gzip.compress((V/'tic.ecsv').read_bytes(),mtime=0))
    z=pd.read_csv('results/tic425561347/field.csv',float_precision='round_trip')
    z=z[z.source_id.isin([6756796546689632128,6756796546685750272])]
    assert len(z)==2
    z[['source_id','designation','ID','ra','dec','phot_g_mean_mag']].to_csv(d/'gaia.csv',index=False)
    for s in [27,67,92,94]:
        with np.load(S/f'tp_{s}.npz',allow_pickle=False)as data:
            np.savez_compressed(d/f'tp_{s}.npz',TIME=np.nanmedian(data['TIME']),mask=data['mask'])
        (d/f'tp_{s}.wcs').write_bytes((S/f'tp_{s}.wcs').read_bytes())
    src=Path('src/tic425_stress.py').read_text()
    text=next(ast.get_source_segment(src,item)for item in ast.parse(src).body if getattr(item,'name',None)=='target')
    text=text.replace("V/'tic.ecsv'","SRC/'tic.ecsv.gz',format='ascii.ecsv'").replace("f'results/tic{tic}/field.csv'","SRC/'gaia.csv'")
    text=text.replace("t.TESS_images.append(np.nanmedian(z['FLUX'][:250],axis=0))","t.TESS_images.append(np.zeros(mask.shape))  # display only")
    code="""\"\"\"Regenerate the stellar field and aperture through project-specific inputs.

Exported from src/tic425_stress.py by src/tic425_release_scene.py. The
calibration only needs the masks, mid-times and WCS. No observation is
requested online. Use the separate triceratops environment.
\"\"\"
import json
from pathlib import Path
import numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.coordinates import SkyCoord
import triceratops.triceratops as tr
from audit import HERE,require
"""
    (C/'camera.py').write_text(code+'\n'+text+'\n'+Path('src/tic425_camera_tail.txt').read_text())
if __name__=='__main__':export()
