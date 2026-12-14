"""Guard the nearest earlier Kepler program with its exact Gaia source propagated over both epochs."""
from alignment import *
import gavo
def run():
 tab=D.parent/'short/metadata.csv'
 peer=next(v for v in read(tab)if v['KIC']=='10454492');assert peer['GaiaDR3']=='2131433187715612800'
 other=gavo.tap('short','SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaia.dr3lite WHERE source_id=2131433187715612800')
 assert other and len(other)==1
 obj=other[0];assert obj['source_id']==peer['GaiaDR3']and obj['pmra']and obj['pmdec']
 err=sep(peer,obj,2000.);assert err<1.
 cones=json.load((D/'cones3.json').open())['10454632']
 sources={v['GaiaDR3']for v in read(D/'field_guard.csv')if v['host']=='10454632'}
 results={}
 for z in cones:
  if z['source_id']in sources:results[z['source_id']]=min(sep(dict(zip(('ra','dec'),position(obj,y))),dict(zip(('ra','dec'),position(z,r))),2000.)for y in EPOCHS for r in EPOCHS)
 assert set(results)==sources
 precision=gavo.tap('edge_precision','SELECT source_id,ra,dec,ra_error,dec_error,pmra,pmdec,pmra_error,pmdec_error FROM gaia.dr3lite WHERE source_id IN (2131433187715612800,2131432771100350080)')
 assert len(precision)==2 and min(results,key=results.get)=='2131432771100350080'
 # Sum worst-axis 5-sigma offsets through the full 2000--2027 frame range, without independence assumption.
 bound=sum(5.e-3*(float(t['ra_error'])+float(t['dec_error'])+16.*(float(t['pmra_error'])+float(t['pmdec_error'])))for t in precision)
 kepler=min(sep(dict(zip(('ra','dec'),position(t,y))),dict(zip(('ra','dec'),position(obj,r))),2000.)for y in EPOCHS if 2009<=y<=2013.5 for r in EPOCHS if 2009<=r<=2013.5 for t in cones if t['source_id']in sources)
 assert kepler-bound>125. and min(results.values())-bound>125.
 print('Uncertainty and Kepler minimum',bound,kepler,min(results.values())-bound)
 print('Short',err,min(results.values()),results[cones[0]['source_id']],obj['pmra'],obj['pmdec'])
 save(D/'edge.json',dict(sha=digest(tab.read_bytes()),peer=peer['KIC'],GaiaDR3=peer['GaiaDR3'],separation=results,motion=obj,bound=bound,kepler=kepler,guarded=min(results.values())-bound))
 assert min(results.values())>125.
if __name__=='__main__':run()
