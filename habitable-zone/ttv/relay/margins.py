"""Test all Gaia sources on the 10 fields against motion of any parent neighbor within 151.2 arcsec."""
from alignment import *
import gavo
from astropy.coordinates import SkyCoord
import astropy.units as unit
def run():
 root=D.parent.parent/'astra-exoplanets/habitable-zone'
 fields=read(D/'field_guard.csv');hosts={v['host']for v in fields}
 source=[v for z in ('kepler','temper')for v in read(root/z/'roster.csv.gz')if v['KIC']not in hosts]
 cones=json.loads((D/'cones3.json').read_bytes())
 by={v['source_id']:v for s in cones.values()for v in s}
 def coords(r):return SkyCoord([float(t['ra'])for t in r]*unit.deg,[float(t['dec'])for t in r]*unit.deg)
 j,l,d,_=coords(fields).search_around_sky(coords(source),.042*unit.deg)
 matches=[(source[u],fields[v])for u,v in zip(j,l)]
 p={h['KIC']:h for h,_ in matches};print('margin',len(p),len(matches),flush=True)
 def condition(v):return f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{v['ra']},{v['dec']},0.002))"
 q=[]
 for i in range(0,len(p),3):
  where=' OR '.join(condition(v)for v in list(p.values())[i:i+3])
  tmp=gavo.tap('margin'+str(i),"SELECT TOP 900 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia.dr3lite WHERE "+where)
  if not tmp:raise ValueError('margin',i)
  if tmp:assert len(tmp)<900;q.extend(tmp)
 out=[]
 for peer,h in matches:
  u=min(q,key=lambda t:sep(peer,t,2000.))if q else None
  status=dict(KIC=h['host'],gaia=h['GaiaDR3'],other=peer['KIC'])
  if u and sep(peer,u,2000.)<1.5 and u['pmra']and u['pmdec']:
   m=by[h['GaiaDR3']]
   d=min(sep(dict(zip(('ra','dec'),position(u,y))),dict(zip(('ra','dec'),position(m,z))),2000.)for y in EPOCHS for z in EPOCHS)
   out.append(dict(**status,reference=dict(ra=peer['ra'],dec=peer['dec']),source=u['source_id'],offset=sep(peer,u,2000.),min_sep=d,release='DR3',has_motion=True))
  else:out.append(dict(**status,min_sep=0.,has_motion=False))
 out.sort(key=lambda r:r['min_sep']);save(D/'margins.json',out)
 print('minima',[(k,round(min(v['min_sep']for v in out if v['KIC']==k),2))for k in sorted({z['KIC']for z in out})])
if __name__=='__main__':run()
