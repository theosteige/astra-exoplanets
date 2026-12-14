"""Review tag contents and file associations from the archived ExoFOP responses."""
from freeze import D,digest,load
import argparse,re,json
def fields(obj,path=''):
 if isinstance(obj,list):
  for j,v in enumerate(obj):yield from fields(v,path+'/'+str(j))
 if isinstance(obj,dict):
  for k,v in obj.items():
   if k.lower().endswith(('tag','tags'))and v:yield [path+'/'+k,v]
   yield from fields(v,path+'/'+k)
def review(root):
 out={}
 for k in ['8036287','9508904','8228998','2970670']:
  ar=root/k;meta=D/'prior'/k
  raw={}
  for n in ['target.json','target.html']:
   p=ar/n;h=load(meta/(n+'.meta.json'))['sha256']
   assert digest(p)==h
   raw[n]=p.read_text()
  data=json.loads(raw['target.json'])
  html={}
  for m in re.finditer(r'var\s+rowData([0-9]*)\s*=\s*',raw['target.html']):
   i=m[1]or'1';assert i not in html
   html[i]=json.JSONDecoder().raw_decode(raw['target.html'][m.end():])[0]
  x=list(fields(data));y=list(fields(html))
  w=load(meta/'screen.json')
  assert [v[0]for v in x]==w['json_tags']
  assert [v[0]for v in y]==w['html_tags']
  periods=[{key:v.get(key)for key in ['name','per','ptag']}for v in data.get('planet_parameters')or[]if v.get('per')]
  expected={'8036287':[1.444453798,1.44445234],'2970670':[.947554749]}.get(k,[])
  assert [float(v['per'])for v in periods]==expected
  assert not (data.get('tois')or data.get('ctois')or data.get('time_series'))
  assert 'CTOIs 0'in w['html']and 'Community Planet Candidates 0'in w['html']
  assert not w['local']and not w['zenodo']['n']
  if k=='8036287':
   assert w['datacite']['n']==1 and w['datacite']['items'][0][0]=='10.5281/zenodo.24133037'
  else:assert not w['datacite']['n']
  assert not any(v['fplname']or v['ftoi']for v in w['files'])
  assert w['html_ok'] and all(w['status'].values())
  out[k]=dict(tags=x,grid_tags=y,periods=periods,files=len(w['files']),nasa=w['nasa'],datacite=w['datacite'],zenodo=w['zenodo'])
 return out
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--artifacts',type=__import__('pathlib').Path,default=D/'prior')
 p.add_argument('--write',action='store_true')
 args=p.parse_args();v=review(args.artifacts)
 dest=D/'prior_review.json'
 if args.write:
  with dest.open('x')as f:print(json.dumps(v,indent=1,allow_nan=False),file=f)
 else:assert v==load(dest)
 for k,z in v.items():print(k,len(z['periods']),len(z['tags']),len(z['grid_tags']),z['files'])
