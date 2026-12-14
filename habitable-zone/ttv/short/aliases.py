"""TIC, J2000 positional alias recovery without observing data."""
from pathlib import Path
import metadata_fetch as m
import csv,math,json
D=Path(__file__).resolve().parent
def run():
 m.P=D/'field'
 stars=list(csv.DictReader((D/'metadata.csv').open()));fields=json.loads((D/'cones.json').read_text())
 out=[]
 for r in stars:
  if r['GaiaDR3']and r['TIC']:continue
  k=r['KIC'];g=fields[k][0]
  dt=2000.-float(g['ref_epoch']);c=math.cos(math.radians(float(g['dec'])))
  x=float(g['ra'])+dt*float(g['pmra'])/3.6e6/c;y=float(g['dec'])+dt*float(g['pmdec'])/3.6e6
  args={'-source':'IV/39/tic82','-out':'TIC,RAJ2000,DEJ2000,GAIA,KIC,Tmag,2MASS','-out.max':120,'-c':f'{x:.8f} {y:+.8f}','-c.rs':10.}
  b=m.fetch('alias_'+k+'.tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',args,cap=320000)
  if not b or b'#ERROR'in b:continue
  lines=[x for x in b.decode().splitlines()if x.strip()and not x.startswith('#')]
  if len(lines)<4:continue
  z=[{n:s.strip()for n,s in row.items()}for row in csv.DictReader([lines[0],*lines[3:]],delimiter='\t')]
  q=sorted([dict(t,sep2000=3600.*math.hypot((float(t['RAJ2000'])-x)*c,float(t['DEJ2000'])-y))for t in z],key=lambda a:a['sep2000'])
  print(k,q[:2])
  if q and q[0]['KIC']==k and q[0]['sep2000']<.75 and r['tm_designation'].endswith(q[0]['2MASS'])and q[0]['2MASS']:
   out.append(dict(dr4=g['source_id'],**q[0]))
 m.save(D/'known_ids.json',out);print('Resolved',len(out))
if __name__=='__main__':run()
