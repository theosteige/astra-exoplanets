"""Lossless packing of completed TESSCut experiments using their signed receipts."""
import sys,json
from pathlib import Path
import revisit_pack as packer
BASE=Path('mixed_pixels')
def mixed_inputs():
    resources={}
    top=packer.ROOT.parent/'reports'
    files=[top/f'mixed{i}'/'cuts_receipts.json' for i in (8,9,10,12)]
    files.extend(top/f'tic{i}'/'pixels/inputs.json' for i in (312660522,423840582))
    for p in files:
        bundle=json.loads(p.read_bytes())
        rows=[x['cut'] for x in bundle.values()] if isinstance(bundle,dict) else bundle
        for r in rows:
            if 'sha256' not in r:continue
            t,s=r['tic'],r['sector']
            f=BASE/str(int(t))/f'{int(s)}.fits'
            assert not f.is_symlink() and f.resolve().is_relative_to(BASE.resolve())
            original=json.loads(f.with_suffix('.json').read_bytes())
            # The analysis adds a retained-count and native cadence summary.
            assert {k:r[k] for k in original}==original
            assert {'bytes','sha256','tic','sector','seal'}<=original.keys()
            record={**original,'job':dict(tic=t,sector=s)}
            assert f not in resources or resources[f]==record
            resources[f]=record
    assert len(resources)==42
    return resources
if __name__=='__main__':
    packer.inputs=mixed_inputs
    packer.main(*sys.argv[1:])
