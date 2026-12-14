"""Audit published identifier, label and period fields for primaries and Gaia neighbors."""
from identity import *
def run():
 groups={r['KIC']:r for r in read(D/'pilot.csv')}
 target={v['dr4']:k for k,v in json.loads((D/'aliases.json').read_bytes()).items()}
 rendered={v['GaiaDR3']:v for v in read(D/'field.csv')if v['host']in groups and v['science']=='0'}
 assert set(target).isdisjoint(rendered)
 index={**target,**{j:r['host']for j,r in rendered.items()}}
 hits=[];coverage={};guide=[]
 for p in sorted((D/'gaia').glob('*.json')):
  job=json.loads(p.read_text())
  if 'requested_fields'not in job:continue
  key=job['requested_fields'][1]
  assert key in ('known_system','frequency','transit_period','period')
  assert job['targets']==index
  coverage.setdefault(key,[]).append(p.name)
  for match in job['exact']:
   sid=str(match['source_id']);h=index[sid]
   assert sid in rendered and key=='period'
   r=rendered[sid]
   guide.append(dict(KIC=h,GaiaDR3=sid,peer=r['KIC'],kind='GaiaDR4_NSS',P=match[key],G=r['G'],separation=r['sep_min']))
   hits.append(dict(kind=key,host=h,**match))
 assert len(hits)==7 and len(set(v['GaiaDR3']for v in guide))==5
 for r in read(K/'koi.csv.gz'):
  for j,n in rendered.items():
   if n['KIC']==r['kepid']and r['koi_period']:
    guide.append(dict(KIC=n['host'],GaiaDR3=j,peer=n['KIC'],kind=r['kepoi_name'],P=float(r['koi_period']),G=n['G'],separation=n['sep_min']))
 for r in read(K/'ps.csv.gz'):
  sid=r['gaia_dr3_id'].split()[-1] if r['gaia_dr3_id']else''
  if sid in rendered and r['pl_orbper']:
   n=rendered[sid]
   guide.append(dict(KIC=n['host'],GaiaDR3=sid,peer=n['KIC'],kind=r['pl_name'],P=float(r['pl_orbper']),G=n['G'],separation=n['sep_min']))
 report={}
 for k in groups:
  modes={float(v['period'])for v in read(D/'masks.csv')if v['kepid']==k}
  for path,col,idkey in [('kois','koi_period','kepid'),('tce','tce_period','kepid'),('ps','pl_orbper','KIC')]:
   modes.update(float(v[col])for v in read(D/(path+'.csv'))if v[idkey]==k)
  modes.update(float(z['per'])for z in json.loads((D/'prior_review.json').read_bytes())[k]['models'])
  report[k]=dict(ordinary_catalog=sorted(modes),prior_modes=sorted(set(v['P']for v in guide if v['KIC']==k)))
 save(D/'public_periods.json',report);write(D/'other_clock.csv',guide)
 save(D/'near_archive.json',dict(positions=index,primary=target,coverage=coverage,identified=hits,caveat='Exact DR3 identities for neighbors can miss source reassignment. No epoch values used. No assumption of public catalog completeness.'))
 print('DR4 IDs',len(index),'primary',len(target),'adjacent',len(rendered),'additional periods',len(guide))
if __name__=='__main__':run()
