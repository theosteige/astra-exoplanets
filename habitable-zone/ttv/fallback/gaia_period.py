"""Restrict byte ranges to catalog source identifiers, published labels and reported periods."""
from aggregate import *
def region(v):
 i=int(v)
 return f'{i>>59:X}'+''.join(str((i>>(59-2*n))&3)for n in range(1,13))
def project(tag):
 if tag=='known':
  prefix='Gaia/gdr4/Performance_verification/GaiaExoplanetCandidates/data/'
  source=inventory(prefix);assert source['truncated']=='false'and len(source['items'])==1
  file,(n,etag)=next(iter(source['items'].items()))
  return [meta(file,n,etag,tag,['source_id','known_system','gaia_candidate_id','gaia_confirmed_id','origin','solution_type'])]
 stem={'planet':'VariPlanetaryTransit','eb':'VariEclipsingBinary'}[tag]
 prefix=f'Gaia/gdr4/Variability/{stem}/data/'
 source=inventory(prefix)
 if source['truncated']=='true':
  assert tag=='eb'and all(region(s).startswith('32')for s in ids)
  assert source['dirs']==sorted(source['dirs'])and source['dirs'][-1]>prefix+'region=33'
  assert not any(t==prefix+'region=3/'for t in source['dirs'])
  check=inventory(prefix+'region=32')
  assert set(check['dirs'])=={v for v in source['dirs']if v.startswith(prefix+'region=32')}
  source=check
 assert source['truncated']=='false'
 reg={s:[]for s in ids};parts=set();parts_seen=set()
 for s in ids:
  reg[s]=[r for r in source['dirs']if region(s).startswith(r.split('=')[-1].strip('/'))]
  assert len(reg[s])<=1
  parts.update(reg[s])
 print(tag,'regions',len(parts),'absent prefix',[ids[s]for s in ids if not reg[s]],flush=True)
 doc=[]
 for name in sorted(parts):
  sub=inventory(name)
  assert sub['truncated']=='false' and not sub['items']
  for inner in sub['dirs']:
   a=inventory(inner)
   assert a['truncated']=='false'and not a['dirs']
   for item,(n,etag)in a['items'].items():
    fields=['source_id','transit_period']if tag=='planet'else ['source_id','frequency']
    assert item not in parts_seen and stem in item and 0<n<24000000 and len(parts_seen)<100
    parts_seen.add(item)
    doc.append(meta(item,n,etag,item.split('/')[-1].split('.')[0],fields))
 (D/(tag+'_regions.json')).write_text(json.dumps(reg,indent=1)+'\n')
 return doc
if __name__=='__main__':
 for tag in sys.argv[1:]:
  docs=project(tag)
  print('Verified',tag,len(docs),sum(v['nrows']for v in docs),sum(len(v['exact'])for v in docs),flush=True)
