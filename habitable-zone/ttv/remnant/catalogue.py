"""Audit raw ExoFOP metadata including tags, notes, files and labels. No attachments opened."""
from shortlist import *
from inspect_prior import inspect
import re,collections
def run():
 aliases={};summary={};info=inspect(D,D/'prior');s={v['KIC']:v for v in read(D/'pilot.csv')};terms=json.loads((D/'local.json').read_text())['terms']
 assert set(info)==set(s)==set(WATCH)
 for k,h in s.items():
  p=D/'prior'/k;j=json.loads((p/'target.json').read_bytes())
  page=json.loads((p/'screen.json').read_bytes());assert all(page['status'].values())
  names=j['basic_info']['star_names'].split(', ');dr4=next(v[9:]for v in names if v.startswith('Gaia DR4 '))
  aliases[k]=dict(TIC=h['TIC'],dr4=dr4,aliases=names,extra=[r for r in names if r not in terms[k]])
  grid={};html=(p/'target.html').read_text()
  for u in re.finditer(r'var\s+rowData([0-9]*)\s*=\s*',html):
   grid[u[1]or'1']=json.JSONDecoder().raw_decode(html[u.end():])[0]
  def walk(obj,path=''):
   if isinstance(obj,dict):
    for key,a in obj.items():
     if a and (key.lower().endswith(('tag','tags','notes','comment','comments'))or key=='pnotes'):
      yield dict(key=path+'/'+key,body=a)
     yield from walk(a,path+'/'+key)
   if isinstance(obj,list):
    for i,v in enumerate(obj):yield from walk(v,path+'/'+str(i))
  tags=list(walk(j));data=list(walk(grid))
  models=[{t:v.get(t)for t in ('name','candname','disp','per','per_e','pnotes','ptag')}for v in j['planet_parameters'] if v.get('name')]
  files=[{t:v.get(t)for t in ('fname','ftype','fdesc','ftag','fplname','ftoi')}for v in j['files']]
  row=dict(aliases=names,json_fields=tags,html_grid_fields=data,models=models,TOI=j['tois'],CTOI=j['ctois'],file_metadata=files,counts=dict(collections.Counter(v['ftype']for v in files)),NASA=page['nasa'],datacite=page['datacite'],zenodo=page['zenodo'])
  summary[k]=row
  print(k,row['counts'],[v['per']for v in models],collections.Counter(v['key'].split('/')[-1]for v in tags),collections.Counter(v['key'].split('/')[-1]for v in data))
  for v in tags+data:
   if not str(v['body']).isnumeric():print('textual',k,v['key'],str(v['body'])[:100])
 save(D/'prior_review.json',summary);save(D/'aliases.json',aliases)
 write(D/'identities.csv',[dict(KIC=k,dr4=aliases[k]['dr4'],TIC=v['TIC'],GaiaDR3=v['GaiaDR3'],tm_designation=v['tm_designation'],**{'2MASS':v['tic_tm']})for k,v in s.items()])
if __name__=='__main__':run()
