"""Check proper motions of parent directions that could endanger the 125 arcsec exclusion."""
from alignment import *
import gavo
from astropy.coordinates import SkyCoord
import astropy.units as unit
def run():
 project=D.parent.parent/'astra-exoplanets/habitable-zone'
 a=read(D/'pilot.csv');source=read(project/'kepler/roster.csv.gz')+read(project/'temper/roster.csv.gz')
 def coords(r):return SkyCoord([float(t['ra'])for t in r]*unit.deg,[float(t['dec'])for t in r]*unit.deg)
 j,l,d,_=coords(a).search_around_sky(coords(source),.042*unit.deg)
 matches=[(source[u],a[v])for u,v in zip(j,l)if source[u]['KIC']!=a[v]['KIC']]
 p={h['KIC']:h for h,_ in matches};print('margin',len(p),len(matches),flush=True)
 def condition(v):return f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{v['ra']},{v['dec']},0.002))"
 q=[]
 for i in range(0,len(p),16):
  where=' OR '.join(condition(v)for v in list(p.values())[i:i+16])
  tmp=gavo.tap('margin'+str(i),"SELECT TOP 900 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia.dr3lite WHERE "+where)
  if tmp:assert len(tmp)<900;q.extend(tmp)
 by=json.loads((D/'cones3.json').read_text());out=[]
 for peer,target in matches:
  u=min(q,key=lambda t:sep(peer,t,2000.))if q else None
  if u and sep(peer,u,2000.)<1.5 and u['pmra']and u['pmdec']:
   m=by[target['KIC']][0]
   d=min(sep(dict(zip(('ra','dec'),position(u,y))),dict(zip(('ra','dec'),position(m,z))),2000.)for y in EPOCHS for z in EPOCHS)
   out.append(dict(KIC=target['KIC'],other=peer['KIC'],reference=dict(ra=peer['ra'],dec=peer['dec']),source=u['source_id'],offset=sep(peer,u,2000.),min_sep=d,release='DR3',has_motion=True))
  else:out.append(dict(KIC=target['KIC'],other=peer['KIC'],min_sep=0.,has_motion=False))
 out.sort(key=lambda r:r['min_sep']);save(D/'margins.json',out)
 print('minima',[(v['KIC'],v['other'],round(v['min_sep'],3))for v in out[:6]])
if __name__=='__main__':run()
