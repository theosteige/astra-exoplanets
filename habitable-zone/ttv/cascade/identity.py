"""Static roster manipulation only. Does not open series, headers, masks, and has no network effects."""
from pathlib import Path
import csv,hashlib,json,gzip,io,collections,math,os,shutil
from collections import Counter
D=Path(__file__).resolve().parent;I=D.parent/'innerguard';P=D.parent.parent;A=P/'astra-exoplanets/habitable-zone'
def digest(buf):return hashlib.sha256(buf).hexdigest()
def read(p):
 a=gzip.decompress(p.read_bytes())if p.name.endswith('.gz')else p.read_bytes()
 return list(csv.DictReader(io.StringIO(a.decode('utf-8-sig'))))
def write(p,arr):
 assert not p.exists()
 y=io.StringIO();w=csv.DictWriter(y,list(dict.fromkeys(k for r in arr for k in r)))
 w.writeheader();w.writerows(arr);data=y.getvalue().encode()
 p.write_bytes(gzip.compress(data,mtime=0) if p.name.endswith('.gz') else data)
def save(p,o):
 with p.open('x')as f:print(json.dumps(o,allow_nan=False,indent=1),file=f)
def load(p):return json.loads(p.read_text())
def nums(t):return set(map(int,t.split()))
def packed(t):return ' '.join(map(str,sorted(t)))
def limit():
 assert __debug__ and shutil.disk_usage(D).free>10.50*2**30
