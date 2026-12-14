"""Offline replay of the ZTF count-based sensitivity calculation only."""
from zx_signal import *
import tempfile
def verify():
    with tempfile.TemporaryDirectory(dir=Path.cwd(),prefix='.zx-review-')as folder:
        target=Path(folder);forecast(target)
        for k in ['coverage','matches','scenarios','priorities']:
            a=k+'.csv.gz'
            if dig(target/a)!=dig(Z/a):raise ValueError('rebuild discrepancy '+a)
    print('PASS. Four count-only tables match. No network or series used.')
if __name__=='__main__':verify()
