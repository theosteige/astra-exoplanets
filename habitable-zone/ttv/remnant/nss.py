"""Cross-reference only published Gaia DR4 NSS source identifiers and periods."""
from gaia_period import *
def run():
 prefix='Gaia/gdr4/Non-single_stars/NssTwoBodyOrbit/data/'
 regions=inventory(prefix);parts={};queue=set()
 for s in ids:
  hits=[v for v in regions['dirs']if region(s).startswith(v.split('=')[-1].strip('/'))]
  assert len(hits)==1
  parts[s]=hits[0];queue.update(hits)
 records=[]
 for f in sorted(queue):
  inner=inventory(f);assert inner['truncated']=='false'
  all_files=inner['items'].copy()
  for j in inner['dirs']:
   i=inventory(j);assert i['truncated']=='false'and not i['dirs']
   all_files.update(i['items'])
  print(f,len(all_files),sum(v[0]for v in all_files.values()),flush=True)
  assert len(all_files)<=8
  for item,(n,t)in sorted(all_files.items()):
   assert n<24000000
   records.append(meta(item,n,t,item.split('/')[-1].split('.')[0],['source_id','period']))
 a=[v for r in records for v in r['exact']];print('NSS matches',a)
 (D/'orbits.json').write_text(json.dumps(dict(regions=parts,matches=a),indent=1)+'\n')
if __name__=='__main__':run()
