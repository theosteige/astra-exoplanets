"""Supplement the pre-registered discovery screen with an audit of Gaia DR3 identifiers at potential contaminants.
Only the exact public catalog byte slices certified by the static lock are eligible. This code never
opens time series, alters a detection threshold, or authorizes access to any instrument's observations.
"""
from design import D, rows as read, read as load, digest
import json
def save(p,d): p.write_text(json.dumps(d,indent=1)+"\n")
import aggregate
from gaia_period import region
def audit():
 lock=digest(D/'identities.csv')
 pilots={v['KIC']for v in read(D/'roster.csv')if v['science']=='1'}
 others=[v for v in read(D/'field.csv')if v['host']in pilots and not int(v['science'])]
 src={v['GaiaDR3']:v['host']for v in others};assert len(src)==len(others)
 aggregate.D=D/'compared'
 aggregate.D.mkdir(exist_ok=True)
 data={p.name:load(p)for p in (D/'gaia').glob('*.json')};entries=[];seen=set();checked={};sources=[]
 for name,job in data.items():
  if not name.startswith(('Vari','Nss','known')):continue
  if 'requested_fields'not in job:continue
  assert set(job['requested_fields'])<=set('source_id known_system gaia_candidate_id gaia_confirmed_id origin solution_type transit_period frequency period'.split())
  key=job['requested_fields'][1]
  zone=job['source'].split('region=')[1].split('/')[0]if 'region='in job['source']else ''
  aggregate.ids={i:k for i,k in src.items()if region(i).startswith(zone)}
  if not aggregate.ids:continue
  v=aggregate.meta(job['source'],job['size'],job['etag'],name.removesuffix('.json'),job['requested_fields'])
  compare=lambda doc:[(r['status'],r['field'],r['range'],r['sha256'])for r in doc['requested']]
  assert compare(v)==compare(job)
  checked.setdefault(key,set()).update(v['targets'])
  entries.extend(dict(kind=key,host=src[str(z['source_id'])],**z)for z in v['exact'])
  sources.append(dict(key=key,reference=name,identifiers=sorted(v['targets']),requests=v['requested']))
 status=dict(lock=lock,other_positions=len(src),identified=entries,total_covered={k:len(ids)for k,ids in checked.items()},unchecked={k:sorted(src.keys()-ids)for k,ids in checked.items()},references=sources,caveat='Exact-ID comparison of Gaia DR3 source lists with previously accessed Gaia DR4 rows. Revised identities, sparse regions and unpublished or unlisted binary contaminants remain possible. No statistical weight assigned to null matches.')
 p=D/'near_archive.json'
 if p.is_file():
  source=load(p)
  for z in (source,status):
   for item in z['references']:
    for r in item['requests']:r.pop('start');r.pop('end')
  assert source==status
 else:save(p,status)
 print('Neighbor summary',len(src),len(entries),status['total_covered'],flush=True)
if __name__=='__main__':audit()
