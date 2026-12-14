"""Catalog and assignment-only triage after the paired-field survey. No observations."""
import csv,json,gzip,io,hashlib,math,random,statistics as st
from pathlib import Path
D=Path(__file__).resolve().parent;T=D.parent;S=T.parent
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
def write(name,r):
 with (D/name).open('w')as f:
  z=csv.DictWriter(f,fieldnames=list(r[0]));z.writeheader();z.writerows(r)
def assigned():
 root=S/'astra-exoplanets/habitable-zone'
 blocked=set()
 for p in ['temper','kepler']:
  for mark in (root/p).rglob('prospective.json'):blocked.update(str(x['KIC'])for x in json.loads(mark.read_text())['targets'])
  for d in (S/(p+'_reserved')).iterdir():
   if d.name.isdigit():blocked.add(d.name)
  for group in (root/p).iterdir():
   if group.is_dir():blocked.update(a.name for a in group.iterdir()if a.is_dir()and a.name.isdigit())
 for n in ['resonance','interior','companion','wide','binary']:
  blocked.update(t['KIC']for t in read(T/n/'roster.csv'))
 return blocked
