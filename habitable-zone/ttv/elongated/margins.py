"""Re-evaluate all tight parent guard margins with public Gaia movements instead of fixed KIC positions."""
from alignment import *
from astropy.coordinates import SkyCoord
import astropy.units as unit
def run():
 project=D.parent.parent/'astra-exoplanets/habitable-zone'
 source=read(project/'kepler/roster.csv.gz')+read(project/'temper/roster.csv.gz')
 a0={r['KIC']:r for r in read(D/'margin_input.csv')}
 a=list(a0.values())
 def coords(r):return SkyCoord([float(t['ra'])for t in r]*unit.deg,[float(t['dec'])for t in r]*unit.deg)
 j,l,d,_=coords(a).search_around_sky(coords(source),.042*unit.deg)
 matches=[(source[u],a[v])for u,v in zip(j,l)]
 p={h['KIC']:h for h,_ in matches}
 def condition(v):return f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{v['ra']},{v['dec']},0.002))"
 where=' OR '.join(condition(v)for v in p.values()); assert len(where)<4300
 q=tap('margin',"SELECT TOP 900 source_id,ref_epoch,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE "+where)
 assert q and len(q)<900
 by=json.loads((D/'cones.json').read_text())
 out=[]
 for peer,target in matches:
  u=min(q,key=lambda t:sep(peer,t,2000.))
  release='DR4'
  if not u['pmra']or not u['pmdec']:
   prior=tap('prior_motion',"SELECT source_id,ref_epoch,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE source_id="+u['source_id'])
   assert len(prior)==1 and prior[0]['source_id']==u['source_id'] and sep(prior[0],u,2017.5)<.02
   u=prior[0];release='DR3'
  m=by[target['KIC']][0]
  d=min(sep(dict(zip(('ra','dec'),position(u,y))),dict(zip(('ra','dec'),position(m,z))),2000.)for y in EPOCHS for z in EPOCHS)
  out.append(dict(KIC=target['KIC'],other=peer['KIC'],reference=dict(ra=peer['ra'],dec=peer['dec']),source=u['source_id'],offset=sep(peer,u,2000.),min_sep=d,release=release,has_motion=bool(u['pmra']and u['pmdec'])))
 out.sort(key=lambda r:r['min_sep'])
 meta=json.loads((D/'static/margin.csv.meta.json').read_text())
 save(D/'margins.json',dict(meta=meta,result=out))
 for r in out:print(r['KIC'],r['other'],round(r['offset'],3),round(r['min_sep'],3),r['has_motion'])
if __name__=='__main__':run()
