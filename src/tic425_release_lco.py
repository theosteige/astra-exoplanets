"""Export small zs cutouts and catalog offsets, without temporary download links."""
import json,hashlib
from pathlib import Path
import numpy as np
P=Path("data/focused/425561347/public_lco")
D=Path("release/TOI-2215/inputs")
images=[]
metadata=[]
for f in sorted(P.glob('*_images.npz')):
    h=json.loads(f.with_suffix('.json').read_text())
    assert hashlib.sha256(f.read_bytes()).hexdigest()==h['extracted']
    with np.load(f)as z:
        assert h['select']==[0,134,1518]
        a=z['im'][:2]
        assert np.isfinite(a).all() and a.max()<h['sat']
        images.append(a.copy())
        xy=np.c_[z['dx'],z['dy']]
        frame=dict(centers=z['centers'][:2].tolist(),se=xy[1].tolist(),
                   north=xy[2].tolist(),other=(xy[122]-xy[134]).tolist(),
                   reference=xy[134].tolist())
        for k in ['id','inst','time','seeing','read','gain','api','head_digest','sections',
                  'file','full_file_sha','sat','xy','scale','air']:
            if k in h:frame[k]=h[k]
        metadata.append(frame)
assert len(metadata)==25
np.savez_compressed(D/'zs_pairs.npz',images=np.stack(images))
(D/'zs_frames.json').write_text(json.dumps(metadata,indent=1)+'\n')
print('Exported',len(metadata),'LCO image pairs')
# Include the exact low-level PSF comparison model used in the original test.
main=Path("src/tic425_lco.py").read_text()
pair=Path("src/tic425_lco_diff.py").read_text()
t='''"""Shared empirical image model copied from the source analysis."""
import numpy as np
from types import SimpleNamespace as NS
from scipy.interpolate import BSpline
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.linalg import svd
R=19
J,I=np.mgrid[-R:R+1,-R:R+1].astype(float)
RAD=np.hypot(I,J)
'''
t+=main[main.index('def moment('):main.index('def inventory(')]
t+=pair[pair.index('def angular('):pair.index('def couples(')]
(D.parent/'halo.py').write_text(t)
