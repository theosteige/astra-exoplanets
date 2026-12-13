"""Catalog and identifier check. Public recognition alone does not establish or exclude a transit."""
from pathlib import Path
import re,json,hashlib,zipfile,csv
from late_roster import read,LATE,digest,utc
def run():
 src=Path('../refs');reports=sorted(src.glob('tess-*.md'));trees=[src/'exo_tree.txt',src/'sky_tree.txt']
 papers={str(f):f.read_text()for f in reports+trees}
 meta=json.loads(Path('h_meta.json').read_bytes());assert str(meta['id'])=='24033274'
 for d in meta['files']:
  f=Path('h_'+d['key']);assert 'md5:'+hashlib.md5(f.read_bytes()).hexdigest()==d['checksum']
 papers['h_README.md']=Path('h_README.md').read_text()
 with zipfile.ZipFile('h_exoplanets_zenodo.zip')as f:
  for p in f.namelist():
   if p.endswith(('.md','.json','.txt','.csv','.py')):
    papers['h_zip/'+p]=f.read(p).decode('utf-8','replace')
 rows=[]
 for x in read(LATE/'records.csv'):
  tic=x['tic'];f=Path('prior_art',tic,'metadata.json')
  if not f.exists():continue
  a=json.loads(f.read_bytes());assert a['sha256']==x['sha256']
  key=' '+str(a.get('names')or'')+' '+x['name']
  aliases=[r'(?<!\d)'+tic+r'(?!\d)']
  for m in re.finditer(r'\bTOI[- ]?(\d+)',key,re.I):aliases.append(r'\bTOI[- _]?'+m[1]+r'(?!\d)')
  aliases.extend(re.findall(r'\b(?:\d{16,21}|J\d{8}[-+]\d{7})\b',key))
  rx=re.compile('|'.join(sorted(set(aliases))),re.I);hits=[]
  for name,data in papers.items():
   found=rx.search(data)
   if found:hits.append(dict(source=name,matched_identifier=found[0]))
  v=[v for v in read('reference_periods.csv')if v['tic']==tic]
  rows.append(dict(tic=tic,host=x['name'],identifiers=a.get('names'),matched=hits,catalog_periods=v,models=x['models'],raw_metadata_sections=a['sections']))
 out=dict(utc=utc(),scope='TIC, TOI and Gaia/2MASS aliases in H archive text, repository path manifests and local TESS reports. Public target JSON with tag and upload inventories. Unopened files and other literature remain separate checks.',h_doi=meta['doi'],sources={str(f):digest(f)for f in reports+trees+[Path('h_README.md'),Path('h_exoplanets_zenodo.zip'),Path('h_meta.json')]},trees=[f.read_text().splitlines()[0]for f in trees],records=rows)
 (LATE/'public_matches.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
 print('identifier matches',[(r['tic'],r['matched'])for r in rows])
if __name__=='__main__':run()
