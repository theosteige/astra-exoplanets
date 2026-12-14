"""Public prior-art checks. Inspect metadata only. Do not fetch attached observations."""
from identity import D,csv,json,read as rows
import metadata_fetch as metadata
from metadata_fetch import load,fetch
import sys
Z=D
from inspect_prior import tags
import re
def live(k):
 source=load(Z/'local.json')
 with (Z/'identity.csv').open()as f:row=next(v for v in csv.DictReader(f)if v['KIC']==str(k))
 tid=row['TIC'];terms=source['terms'][str(k)]
 folder=Z/'prior'/str(k);folder.mkdir(parents=True,exist_ok=True)
 metadata.P=folder
 rec=dict(KIC=k,aliases=terms,TIC=tid,local=source['hits'][str(k)],tce=[v for v in rows(D/'tce.csv')if int(v['kepid'])==k],status={})
 def get(name,url,p=None):
  b=fetch(name,url,p,cap=4_000_000);rec['status'][name]=bool(b)
  return b
 b=get('target.json',f'https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json')
 if b:
  try:
   a=json.loads(b);assert str(a['basic_info']['tic_id'])==tid
   rec['json_tags']=tags(a)
   rec['names']=a['basic_info']['star_names']
   rec['counts']={k:len(v or [])for k,v in a.items()if k in ['planet_parameters','files','tois','ctois','stellar_companions','spectroscopy','imaging','time_series']or 'notes'in k or 'tags'in k}
   rec['files']=[{h:v.get(h)for h in ['ftype','fname','fdesc','ftag','fplname','ftoi']}for v in a.get('files',[])or []]
   rec['planet_fields']=[{h:t for h,t in v.items()if 'period'in h or 'name'in h or h in ['p','pl_orbper','epoch','depth','toi','tag']}for v in a.get('planet_parameters',[])or []]
   print('FOP',k,rec['names'],rec['counts'],rec['files'][:2],flush=True)
  except Exception as e:rec['target_error']=repr(e)[:140]
 b=get('target.html',f'https://exofop.ipac.caltech.edu/tess/target.php?id={tid}')
 if b:
  s=b.decode(errors='replace')
  matches=[' '.join(re.sub('<[^>]*>',' ',line).split())for line in s.splitlines()if 'Community Planet Candidates'in line or 'CTOIs'in line or 'Community Tags'in line]
  rec['html']=[x for x in matches if len(x)<120]
  rec['html_ok']=tid in s and len(s)>30000 and 'CTOI'in s
  ds={}
  for m in re.finditer(r'var\s+rowData([0-9]*)\s*=\s*',s):
   i=m[1]or'1';ds[i]=json.JSONDecoder().raw_decode(s[m.end():])[0]
  rec['html_tags']=tags(ds);rec['html_rows']={i:len(t or[])for i,t in ds.items()}
 nasa='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
 rec['nasa']={}
 for tag,query in [('toi',f'select tid,toi,pl_orbper from toi where tid={tid}'),('koi',f'select kepid,kepoi_name,koi_disposition,koi_period from cumulative where kepid={k}'),('confirmed',f"select pl_name,pl_orbper,tic_id from ps where default_flag=1 and tic_id='TIC {tid}'")]:
  b=get(tag+'.csv',nasa,dict(query=query,format='csv'))
  if b:
   text=b.decode();assert not text.startswith('<')
   rec['nasa'][tag]=list(csv.DictReader(text.splitlines()))
 q=' OR '.join('"'+v+'"'for v in terms if v!=str(k))
 for tag,url,p in [('datacite','https://api.datacite.org/dois',{'query':'('+q+')','page[size]':50}),('zenodo','https://zenodo.org/api/records',dict(q=q,size=25))]:
  b=get(tag+('.html'if tag=='arxiv'else'.json'),url,p)
  if not b:continue
  try:
   if tag=='datacite':
    obj=json.loads(b);rec[tag]=dict(n=obj['meta']['total'],items=[[v['id'],v['attributes']['titles'][0]['title']]for v in obj['data']])
   if tag=='zenodo':
    obj=json.loads(b)['hits'];rec[tag]=dict(n=obj['total'],items=[[v['id'],v['metadata']['title']]for v in obj['hits']])
  except Exception as e:rec[tag+'_error']=repr(e)[:160]
 print('PUBLIC',k,rec.get('nasa'),rec.get('html'),{j:rec.get(j,{}).get('n')for j in ('datacite','zenodo')},flush=True)
 metadata.save(folder/'screen.json',rec)

if __name__=='__main__':
 for k in map(int,sys.argv[1:]):live(k)
