"""Expand tags in the already queried ExoFOP pages. Accept only the recorded digests."""
def tags(obj,path=''):
 rows=[]
 if isinstance(obj,list):
  for n,x in enumerate(obj):rows+=tags(x,f'{path}/{n}')
 if isinstance(obj,dict):
  for k,v in obj.items():
   if k.lower().endswith(('tag','tags'))and v:rows.append(path+'/'+k)
   rows+=tags(v,path+'/'+k)
 return rows
from freeze import *
import priormeta as m
def audit(index):
 st=table(D/'roster.csv')[index-1];tid=st['tic'];folder=D/'literature'/tid;folder.mkdir(parents=True,exist_ok=True);m.P=folder
 aliases=[tid,'TIC '+tid,st['source_id'],st['GAIA_DR2_ID'],st['name_2mass'],'J'+st['name_2mass'],st['key']]
 rec=dict(tic=tid,key=st['key'],aliases=aliases,local=load(D/'crossprior.json')['hits'][st['key']]);flags=rec['status']={}
 def get(name,url,p=None):
  b=m.fetch(name,url,p,cap=4000000);flags[name]=bool(b)
  return b
 base=f'https://exofop.ipac.caltech.edu/tess/target.php?id={tid}'
 b=get('target.json',base+'&json')
 if b:
  doc=json.loads(b);assert str(doc['basic_info']['tic_id'])==tid
  rec.update(names=doc['basic_info']['star_names'],confirmed=bool(doc['basic_info'].get('confirmed_planets')),files=[{k:x.get(k)for k in ['ftype','fname','fdesc','ftag','fplname','ftoi']}for x in doc.get('files')or[]],fields={k:len(v or[])for k,v in doc.items()if k in ('planet_parameters','tois','ctois','stellar_companions','imaging','spectroscopy','time_series','files')or 'tag'in k or 'note'in k},raw_tags=tags(doc))
  print('JSON',tid,rec['names'],rec['fields'],rec['raw_tags'][:6],flush=True)
 b=get('target.html',base)
 if b:
  html=b.decode('utf-8-sig');rows={}
  for hit in re.finditer(r'var\s+rowData([0-9]*)\s*=\s*',html):
   k=hit[1]or'1';assert k not in rows
   rows[k]=json.JSONDecoder().raw_decode(html[hit.end():])[0]
  rec.update(grids={i:len(v or[])for i,v in rows.items()},ten_grids=set(rows)==set(map(str,range(1,11))),html_tags=tags(rows))
  print('HTML',tid,rec['grids'],rec['html_tags'],flush=True)
 nasa='https://exoplanetarchive.ipac.caltech.edu/TAP/sync';rec['nasa']={}
 for tag,q in [('toi',f'select tid,toi,pl_orbper from toi where tid={tid}'),('confirmed',f"select pl_name,pl_orbper,tic_id from ps where default_flag=1 and tic_id='TIC {tid}'")]:
  b=get(tag+'.csv',nasa,dict(query=q,format='csv'))
  if b and not b.startswith(b'<'):rec['nasa'][tag]=list(csv.DictReader(b.decode().splitlines()))
 q=' OR '.join('"'+x+'"'for x in aliases)
 for tag,u,p in [('datacite','https://api.datacite.org/dois',{'query':'('+q+')','page[size]':40}),('zenodo','https://zenodo.org/api/records',dict(q=q,size=25))]:
  b=get(tag+'.json',u,p)
  if b:
   try:
    x=json.loads(b)
    if tag=='datacite':rec[tag]=dict(n=x['meta']['total'],hits=[[v['id'],v['attributes']['titles'][0]['title']]for v in x['data']])
    else:rec[tag]=dict(n=x['hits']['total'],hits=[[v['id'],v['metadata']['title']]for v in x['hits']['hits']])
   except Exception as e:rec[tag+'_issue']=repr(e)[:100]
 print('CAT',tid,rec['nasa'],rec.get('datacite',{}).get('n'),rec.get('zenodo',{}).get('n'),rec['status'],flush=True)
 m.save(folder/'screen.json',rec)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):audit(k)
