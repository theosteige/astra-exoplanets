"""Make the original capture machine root relative only in the exported copy.

On the machine used for the original research this clean filter is configured
in this repository's local Git config. Reading a fresh clone requires no filter.
The image and source digests in every record are preserved byte for byte.
"""
from pathlib import Path
import hashlib,sys
base=Path(__file__).resolve().parents[1]
def relative(x):
    return x.replace((str(base)+'/').encode(),b'')
if __name__=='__main__':
    if len(sys.argv)==1:
        sys.stdout.buffer.write(relative(sys.stdin.buffer.read()))
    else:
        p=Path('provenance/portable-locks.csv')
        if p.exists():raise SystemExit('Original export has already been recorded')
        rows=['file,captured_sha256,portable_sha256']
        for f in sys.argv[1:]:
            b=Path(f).read_bytes();q=relative(b)
            assert b.count((str(base)+'/').encode())==1
            rows.append(f+','+hashlib.sha256(b).hexdigest()+','+hashlib.sha256(q).hexdigest())
        p.write_text('\n'.join(rows)+'\n')
