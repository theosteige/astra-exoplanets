"""Record source digests and external catalog responses without private local paths."""
from design import *
import zipfile,os
def collect():
 parent=D.parent.parent;study=parent/'astra-exoplanets/habitable-zone'
 paths=['ttv/opal/calendar.csv','ttv/eclipse/current.csv','ttv/remnant/assignment.py','refs/kepler/ks.csv.gz','refs/kepler/koi.csv.gz','refs/kepler/ps.csv.gz','refs/kepler/tce.csv.gz']+['astra-exoplanets/habitable-zone/kepler/'+q for q in ('roster.csv.gz','published.csv','training_receipts.jsonl.gz')]
 refs={n:digest(parent/n) for n in paths}
 for n,h in read(D/'history.json')['sources'].items():assert digest(study/n)==h
 assert refs['ttv/opal/calendar.csv']==digest(D/'calendar.csv')
 catalog={};a={};gaia={}
 data=open(D/'preflight_failures.log').read()
 for folder in ['objects','static']:
  for p in sorted((D/folder).glob('*.meta.json')):
   key=str(p.relative_to(D)).removesuffix('.meta.json')
   m=read(p);b=(D/key).read_bytes()
   assert sha(b)==m['sha256'] and len(b)==m['bytes'] and '.fits'not in m['url']
   catalog[key]=m
 for p in sorted((D/'gaia').glob('*.json')):gaia[p.name]=read(p)
 for k in (v['KIC'] for v in rows(D/'roster.csv') if not v['control']):
  root=D/'prior'/k;r=read(root/'screen.json');raw=read(root/'target.json')
  assert str(raw['basic_info']['tic_id'])==r['TIC']and all(r['status'].values())and not raw['ctois']and not raw['tois']and not raw['planet_parameters']
  receipts={}
  for p in sorted(root.glob('*.meta.json')):
   fname=p.name.removesuffix('.meta.json');b=(root/fname).read_bytes();m=read(p)
   assert sha(b)==m['sha256'] and len(b)==m['n']
   receipts[fname]=m
  a[k]=dict(details=r,receipts=receipts,errors=(root/'errors.log').read_text()if(root/'errors.log').exists()else'')
  assert len(receipts)==7 and set(r['status'])==set(receipts)
 assert len(a)==30
 # Original target pages retained separately by hash. No attachment contents are requested.
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as z:
  for n in sorted(catalog):z.writestr(n,(D/n).read_bytes())
  for k,o in sorted(a.items()):
   for name in sorted(o['receipts']):
    if name not in ('target.html','target.json'):z.writestr('prior/'+k+'/'+name,(D/'prior'/k/name).read_bytes())
 (D/'sources.json').write_text(json.dumps(dict(external=refs,catalogs=catalog),indent=1)+'\n')
 (D/'prior_sources.json').write_text(json.dumps(a,indent=1)+'\n')
 (D/'gaia_catalogs.json').write_text(json.dumps(gaia,indent=1)+'\n')
 owners={};trials=rows(D/'field.csv')
 for h in trials:owners.setdefault(h['GaiaDR3'],[]).append(h)
 matches=[]
 for v in rows(D/'gaia_binaries.csv'):
  for r in owners[v['source']]:
   matches.append(dict(KIC=r['host'],source=v['source'],primary=r['science'],sep=r['sep_min'],G=r['G'],catalog=v['cat'],period=v['period']))
 assert not any(h['primary']=='1' for h in matches)
 save(D/'period_links.csv',matches)
 print('sealed static',len(refs),len(catalog),len(a),len(gaia),len(matches))
if __name__=='__main__':collect()
