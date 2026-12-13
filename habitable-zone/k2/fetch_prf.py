"""Fetch official Kepler focal plane characterization files used by the difference-image analysis."""
from prep import get
from pathlib import Path
MODELS={6:'kplr23.1_2011265_prf.fits',17:'kplr09.3_2011265_prf.fits'}
def prf(c):
 f=MODELS[c];p=Path('instrument')/f
 data=get(p,'https://archive.stsci.edu/missions/kepler/fpc/prf/'+f)
 if not data or not data.startswith(b'SIMPLE'):raise ValueError(f)
 return Path('archive')/p
if __name__=='__main__':
 for c in [6,17]:print(prf(c),flush=True)
