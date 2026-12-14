"""Public prior-art checks. Inspect metadata only. Do not fetch attached observations."""
from color_catalog import *
from bs4 import BeautifulSoup
import re
def live(k):
 source=load(Z/'local.json')
 with (Z/'roster.csv').open()as f:row=next(v for v in csv.DictReader(f)if v['KIC']==str(k))
 tid=row['TIC'];terms=source['terms'][str(k)]
 folder=Z/'prior'/str(k);folder.mkdir(parents=True,exist_ok=True)
 metadata.P=folder
 rec=dict(KIC=k,aliases=terms,TIC=tid,local=source['hits'][str(k)],tce=source['dr25_tce'][str(k)],status={})
 def get(name,url,p=None):
  b=fetch(name,url,p,cap=4_000_000);rec['status'][name]=bool(b)
  return b
 b=get('target.json',f'https://exofop.ipac.caltech.edu/tess/target.php?id={tid}&json')
 if b:
  try:
   a=json.loads(b);assert str(a['basic_info']['tic_id'])==tid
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
 nasa='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
 rec['nasa']={}
 for tag,query in [('toi',f'select tid,toi,pl_orbper from toi where tid={tid}'),('koi',f'select kepid,kepoi_name,koi_disposition,koi_period from cumulative where kepid={k}'),('confirmed',f"select pl_name,pl_orbper,tic_id from ps where default_flag=1 and tic_id='TIC {tid}'")]:
  b=get(tag+'.csv',nasa,dict(query=query,format='csv'))
  if b:
   text=b.decode();assert not text.startswith('<')
   rec['nasa'][tag]=list(csv.DictReader(text.splitlines()))
 q=' OR '.join('"'+v+'"'for v in terms if v!=str(k))
 for tag,url,p in [('datacite','https://api.datacite.org/dois',{'query':'('+q+')','page[size]':50}),('zenodo','https://zenodo.org/api/records',dict(q=q,size=25)),('arxiv','https://arxiv.org/search/',dict(query=q,searchtype='all',abstracts='hide',order='-announced_date_first',size=50))]:
  b=get(tag+('.html'if tag=='arxiv'else'.json'),url,p)
  if not b:continue
  try:
   if tag=='datacite':
    obj=json.loads(b);rec[tag]=dict(n=obj['meta']['total'],items=[[v['id'],v['attributes']['titles'][0]['title']]for v in obj['data']])
   if tag=='zenodo':
    obj=json.loads(b)['hits'];rec[tag]=dict(n=obj['total'],items=[[v['id'],v['metadata']['title']]for v in obj['hits']])
   if tag=='arxiv':
    soup=BeautifulSoup(b,'html.parser');items=[v.get_text(' ',strip=True)for v in soup.select('li.arxiv-result .title')]
    rec[tag]=dict(n=len(items),items=items,zero_message='Sorry, your query' in soup.get_text())
  except Exception as e:rec[tag+'_error']=repr(e)[:160]
 print('PUBLIC',k,rec.get('nasa'),rec.get('html'),{j:rec.get(j,{}).get('n')for j in ('datacite','zenodo','arxiv')},flush=True)
 save(folder/'screen.json',rec)
def gaia(k):
 folders=Z/'prior'/str(k);folders.mkdir(parents=True,exist_ok=True)
 metadata.P=folders
 a=pd.read_csv(Z/'neighbors.csv.gz',dtype={'dr4':str})
 x=a[a.KIC==k].iloc[0]
 d=pd.read_csv(Z/'cone'/(x.cone+'.csv'),dtype={'source_id':str})
 dist=2*np.arcsin(np.linalg.norm(xyz(d.ra,d.dec)-xyz([x._RA3],[x._DE3]),axis=1)*.5)*206264.806
 g=d[dist<=20.];assert x.dr4 in set(g.source_id)
 pred=','.join(g.source_id);result={}
 for name in ['vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates','vari_rotation_modulation']:
  sql=f'SELECT TOP 500 * FROM gaiadr4.{name} WHERE source_id IN ({pred})'
  b=fetch(name+'.csv','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),cap=1_000_000)
  if not b or b.lstrip().startswith(b'<'):result[name]=None;continue
  records=list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
  result[name]=[{k:v for k,v in t.items()if 'period'in k or 'frequency'in k or 'source_id'in k or 'model_name'in k}for t in records]
  print('CAT',k,name,str(result[name])[:280],flush=True)
 save(folders/'gaia.json',result)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):live(k);gaia(k)
