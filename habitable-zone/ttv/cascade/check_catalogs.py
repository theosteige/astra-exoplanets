"""Only catalog identities, existing published periods and resulting conservative exclusions."""
from catalog import *
import collections
def main():
 g=D/'gaia'
 aliases=json.loads((D/'alias_sample.json').read_text())
 peers={v['GaiaDR3']:v for v in read(D/'sample_field.csv')}
 seen=collections.Counter();hit=[];records={};veto={}
 for p in sorted(g.glob('*.json')):
  if p.name.startswith('index_'):continue
  a=json.loads(p.read_bytes())
  if 'requested_fields'not in a:continue
  cols=a['requested_fields']
  assert 'source_id'in cols
  assert set(cols)<=set('source_id known_system gaia_candidate_id gaia_confirmed_id origin solution_type transit_period frequency orbital_period period'.split())
  name=next(x for x in ('GaiaExoplanetCandidates','VariPlanetaryTransit','VariEclipsingBinary','NssTwoBodyOrbit')if x in a['source'])
  seen[name]+=a['nrows']
  assert a['source']not in records
  records[a['source']]=dict(name=name,catalog_digest=digest(p.read_bytes()),items=len(a['exact']))
  for x in a['exact']:
   s=str(x['source_id']);src=peers[s];k=src['host'];primary=(aliases[k]['GaiaDR3']==s)
   assert int(primary)==int(src['science'])
   if 'frequency'in x:period=1./float(x['frequency'])
   else:period=x.get('period')or x.get('orbital_period')or x.get('transit_period')
   hit.append(dict(KIC=k,Gaia=s,catalog=name,primary=int(primary),sep=src['sep_min'],G=src['G'],contrast=src['deltaG'],period=period))
   if primary or float(src['sep_min'])<8.:veto.setdefault(k,[]).append(name+'-'+s)
 print('regions',len(records),'rows',seen,'matches',len(hit),'veto',veto)
 assert len(seen)==4
 if hit:write(D/'period_links.csv',hit)
 else:(D/'period_links.csv').write_text('KIC,Gaia,catalog,primary,sep,G,contrast,period\n')
 save(D/'static_exclusions.json',dict(note='Exclude exact primary and any Gaia catalog alert within 8 arcsec. Other matches flagged for full clock/chromaticity and pixel review. IDs from DR3 are only literal crosschecks against DR4. Nonmatching IDs and subthreshold sources remain possible.',veto=veto,sources=records,counts=seen))
if __name__=='__main__':main()
