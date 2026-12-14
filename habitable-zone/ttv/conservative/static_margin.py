"""Guard only small metadata operations. No use in a photometry reader."""
from pathlib import Path
import datetime,shutil
UTC=datetime.timezone.utc
BEGAN=datetime.datetime(2026,12,14,13,16,15,tzinfo=UTC).timestamp()
D=Path(__file__).resolve().parent
def headroom():
 return shutil.disk_usage(D).free/2**30
def tally():
 return sum(p.stat().st_blocks*512 for r in [D,D.parent/'innerguard2'] for p in r.rglob('*') if p.is_file()and p.stat().st_mtime>=BEGAN)
def limit():
 assert __debug__
 x=headroom()
 if x<=9.3:raise OSError('Small static-metadata working margin')
 if x<=10.5 and tally()>12*2**20:raise OSError('Retain six MiB for geometry and verification')
if __name__=='__main__':print(headroom(),tally())
