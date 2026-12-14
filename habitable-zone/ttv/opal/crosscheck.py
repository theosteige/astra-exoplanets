"""Audit screened identities, the raw ExoFOP page digest inventory and injection accounting."""
from freeze import *
def tally(root=D):
 z=load(root/'injection_plan.json');r=keyed(root/'roster.csv');records=[]
 for p in z['plans']:
  k=str(p['KIC']);x=load(root/f"injected/{k}_{p['stratum']:02d}.json")
  assert x['KIC']==int(k)and x['photometry']==load(root/f'derived/{k}.json')['array_sha256']
  assert x['plan']==digest(root/'injection_plan.json') and [q['sign']for q in x['results']]==[1,-1]
  for q in x['results']:records.append(dict(k=k,radius=p['Rp'],stratum=p['stratum'],sign=q['sign'],rank=q['hit']['rank']if q['hit']else None))
 assert len(records)==120
 controls=load(root/'calibration.json');cm=load(root/'community.json');cat=load(root/'local.json')
 assert set(cm)==set(r)==set(cat['hits'])
 assert all(not lst for lst in cat['hits'].values())and not cat['confirmed']
 assert len(controls)==5 and [q['positive']for q in controls]==[1,1,1,None,1]
 assert all(q['positive']==q['inverted']for q in controls)
 for k,x in cm.items():
  assert not (x['confirmed']or x['files']or x['json_tag_fields_populated']or x['html_tag_fields_populated'])
  p=root/'prior'/k;w=load(p/'screen.json')
  assert x['TIC']==r[k]['TIC']==w['TIC'] and not w['planet_fields']and not w['files']and not any(w['counts'].values())
  assert not w['datacite']['n']and not w['zenodo']['n']and not any(w['nasa'].values())
  assert w['html_ok'] and all(s in w['html']for s in ['Community Planet Candidates 0','CTOIs 0'])
  for n in ['target.json','target.html']:
   assert x[n]['sha256']==load(p/(n+'.meta.json'))['sha256']
  for n in ['koi.csv','confirmed.csv','toi.csv','zenodo.json','datacite.json']:
   assert digest(p/n)==load(p/(n+'.meta.json'))['sha256']
 return records
if __name__=='__main__':
 r=tally();print('Paired counts',len(r))
 for a in [1.,1.6,2.4]:
  for s in [1,-1]:
   sel=[q for q in r if q['radius']==a and q['sign']==s]
   print(a,s,len(sel),sum(q['rank']==1 for q in sel),sum(bool(q['rank'])for q in sel))
