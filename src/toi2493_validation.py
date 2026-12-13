"""Use the same unmodified TRICERATOPS package as the primary target."""
from pathlib import Path
import hip_validate as hv,hip_val_catalogs as hc,sys
hc.V=hv.V=Path('data/validation/toi2493')
hv.OUT=Path('results/toi2493/validation')
hv.HIP=hc.HIP=123664207
hv.PLX=10.739375
hc.RA=89.746248;hc.DEC=-21.575094
hv.STARS={'tic':(0.,0.,0.),'spec':(.68,.67,4360.)}
hc.V.mkdir(exist_ok=True,parents=True)
if __name__=='__main__':
    a=sys.argv[1:]
    if a[0]=='fetch':hc.run()
    else:hv.run(a[0],a[1],int(a[2]),int(a[3]),int(a[4]),a[5],float(a[6]),int(a[7]),'123664207_gaia_background.csv')
