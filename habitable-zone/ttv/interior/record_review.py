"""Summarize raw ExoFOP and other public aliases without retrieving associated observing files."""
from prior_tag_review import fields
from freeze import *
import argparse
def run(root=D,out=D/'prior_review.json',write=False):
 z={};masks=read(root/'masks.csv')
 for folder in sorted((root/'prior').iterdir()):
  if not (folder/'screen.json').is_file():continue
  w=load(folder/'screen.json');k=folder.name
  assert str(w['KIC'])==k
  digest_rows={}
  for key,accepted in w['status'].items():
   if accepted:
    item=load(folder/(key+'.meta.json'));assert item['sha256']==digest(folder/key)
    digest_rows[key]=item['sha256']
  expected=[float(t['period'])for t in masks if t['kepid']==k]
  assert expected
  raw=load(folder/'target.json')
  assert raw['basic_info']['tic_id']in [w['TIC'],int(w['TIC'])]
  tags=list(fields(raw));html={};text=(folder/'target.html').read_text()
  for m in re.finditer(r'var\s+rowData([0-9]*)\s*=\s*',text):
   i=m[1]or'1';assert i not in html
   html[i]=json.JSONDecoder().raw_decode(text[m.end():])[0]
  comm=list(fields(html));assert w['json_tags']==[t[0]for t in tags]and w['html_tags']==[t[0]for t in comm]
  periods=[dict(label=v.get('name'),period=v['per'],tag=v.get('ptag'),masked=any(abs(float(v['per'])/p-1.)<.001 for p in expected))for v in raw.get('planet_parameters')or[]if v.get('per')]
  extras=[]
  for tab,key in [('confirmed','pl_orbper'),('koi','koi_period'),('toi','pl_orbper')]:
   for v in w.get('nasa',{}).get(tab,[]):
    if not v[key]or not any(abs(float(v[key])/p-1.)<.001 for p in expected):extras.append([tab,v])
  z[k]=dict(tic=w['TIC'],counts=w['counts'],tags=tags,grid_tags=comm,periods=periods,nasaextra=extras,files=w['files'],html=w['html'],digests=digest_rows,missing=[i for i,y in w['status'].items()if not y],datacite=w.get('datacite'),zenodo=w.get('zenodo'))
  print(k,'unmasked extra periods',[v['period']for v in periods if not v['masked']],extras,'files',len(w['files']),'tags',len(tags),len(comm),'all',all(w['status'].values()),flush=True)
 assert z
 if write:out.write_text(json.dumps(z,indent=1,allow_nan=False)+'\n')
 else:assert load(out)==z
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');p.add_argument('--name',default='prior_review.json')
 a=p.parse_args();run(D,D/a.name,a.write)
