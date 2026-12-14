"""Expand tags in the already queried ExoFOP pages. Accept only the recorded digests."""
from pathlib import Path
import argparse,json,hashlib,re
BASE=Path(__file__).resolve().parent
def load(p):return json.loads(p.read_text())
def tags(obj,path=''):
 rows=[]
 if isinstance(obj,list):
  for n,x in enumerate(obj):rows+=tags(x,f'{path}/{n}')
 if isinstance(obj,dict):
  for k,v in obj.items():
   if k.lower().endswith(('tag','tags'))and v:rows.append(path+'/'+k)
   rows+=tags(v,path+'/'+k)
 return rows
def inspect(directory,artifacts):
 results={}
 for p in sorted((directory/'prior').glob('*/screen.json')):
  row=load(p);k=str(row['KIC']);assert p.parent.name==k
  raw={};reports={}
  for name in ['target.html','target.json']:
   receipt=load(p.parent/(name+'.meta.json'))
   b=(artifacts/k/name).read_bytes();assert hashlib.sha256(b).hexdigest()==receipt['sha256']
   reports[name]=dict(sha256=receipt['sha256'],received=receipt['received'])
   raw[name]=b.decode('utf-8-sig')
  doc=json.loads(raw['target.json']);assert str(doc['basic_info']['tic_id'])==row['TIC']
  rows={}
  for m in re.finditer(r'var\s+rowData([0-9]*)\s*=\s*',raw['target.html']):
   i=m[1]or'1';assert i not in rows
   rows[i]=json.JSONDecoder().raw_decode(raw['target.html'][m.end():])[0]
  assert set(rows)==set(map(str,range(1,11)))
  reports.update(TIC=row['TIC'],json_tag_fields_populated=tags(doc),html_tag_fields_populated=tags(rows),
   confirmed=bool(doc['basic_info'].get('confirmed_planets')),files=len(doc.get('files')or[]),
   html_grid_lengths={i:len(v or[])for i,v in rows.items()})
  results[k]=reports
 return results
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--artifacts',type=Path,default=BASE/'prior',help='directory of the original downloaded target pages, keyed by KIC')
 p.add_argument('--write',action='store_true')
 args=p.parse_args();result=inspect(BASE,args.artifacts)
 path=BASE/'community.json'
 if args.write:
  with path.open('x')as f:json.dump(result,f,indent=1);f.write('\n')
 else:assert load(path)==result
 print('ExoFOP pages',len(result),'filled JSON and grid tags',sum(len(v['json_tag_fields_populated'])+len(v['html_tag_fields_populated'])for v in result.values()))
