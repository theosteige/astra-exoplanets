"""Metadata-only, public early prior screen. Never fetch observation attachments."""
from catalogs import *
import zipfile
from bs4 import BeautifulSoup
BASE=Path('metadata/priority');BASE.mkdir(exist_ok=True,parents=True)
def aliases():
 sample=pd.read_csv('sample.csv');pp=pd.read_csv('published.csv')
 out={}
 for num,tic,gid in [(2529,185408817,'2081897989863673216'),(1422,243271945,'2132069633148965888'),(3444,169460096,'2073740055966698368')]:
  s=sample[sample.num.eq(num)].iloc[0]
  names=list(pp[pp.KIC.eq(s.KIC)].hostname.dropna().unique())
  out[num]=dict(kic=int(s.KIC),tic=tic,gaia=gid,terms=list(dict.fromkeys([*names,f'KOI-{num}',f'KOI {num}',f'K0{num}',f'KIC {s.KIC}',f'TIC {tic}',str(tic),gid,s.tm_designation[7:],s.tm_designation[6:]])))
 return out
def archive(terms):
 old=Path(os.environ['OLD']);hist={}; hits={n:[]for n in terms}
 pats={n:re.compile(rb'(?i)(?<!\d)(?:'+b'|'.join(re.escape(k.encode())for k in v['terms'])+rb')(?!\d)')for n,v in terms.items()}
 roots=[*sorted(Path('../refs').glob('*.md')),*sorted(Path('../refs').glob('*_tree.txt')),*sorted(Path('../ffi/repository').glob('*records.zip')),old/'ref/prior_scan/h24033274_exoplanets_zenodo.zip',old/'ref/nasa_toi.dat',old/'ref/exo_ctoi.dat']
 for f in roots:
  def inspect(n,b):
   for k,r in pats.items():
    if v:=r.search(b):hits[k].append([f.name,n,v.group(0).decode(errors='ignore')])
  if f.suffix=='.zip':
   if f.name.endswith('records.zip'):assert digest(f)==load(f.with_suffix('.meta.json'))['sha256']
   with zipfile.ZipFile(f)as z:
    members=[n for n in z.namelist()if n.lower().endswith(('.md','.json','.csv','.txt','.py','.ipynb','.yaml','.yml','.toml','.js','.ts','.astro','.html','.tsv'))]
    for n in members:inspect(n,n.encode()+b'\n'+z.read(n))
   count=len(members)
  else:inspect(f.name,f.read_bytes());count=1
  hist[f.name]=dict(sha256=digest(f),count=count)
  print(f.name,count,flush=True)
 save(BASE/'local.json',dict(utc=utc(),sources=hist,aliases=terms,hits=hits))
def live(n,d):
 tic=d['tic'];terms=d['terms'];out=dict(num=n,aliases=terms,status={})
 def query(what,u,params=None):
  b=fetch(f'priority/{n}.{what}',u,params=params);out['status'][what]=bool(b)
  return b
 raw=query('exofop.json',f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json')
 if raw:
  try:
   x=json.loads(raw);assert str(x['basic_info']['tic_id'])==str(tic)
   out['names']=x['basic_info']['star_names']
   out['fop_fields']={k:len(v or [])for k,v in x.items()if k in ['tois','ctois','planet_parameters','files','notes','spectroscopy']or'note'in k or'tag'in k}
  except Exception as e:out['fop_error']=repr(e)[:110]
 raw=query('exofop.html',f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}')
 if raw:
  x=raw.decode(errors='replace')
  out['fop_html_complete']=len(raw)>20000 and str(tic)in x and'CTOI'in x
  out['html_terms']=[' '.join(re.sub('<[^>]*>',' ',s).split())[:280]for s in x.splitlines()if re.search('CTOI|tagname|posttag|community|uploaded|ephemeris|candidate',s,re.I)][:100]
 q=' OR '.join('"'+w+'"'for w in terms)
 for tag,url,params in [('datacite.json','https://api.datacite.org/dois',{'query':'('+q+')','page[size]':50}),('zenodo.json','https://zenodo.org/api/records',dict(q=q,size=25)),('nasa_toi.csv','https://exoplanetarchive.ipac.caltech.edu/TAP/sync',dict(query=f'select tid,toi,pl_orbper from toi where tid={tic}',format='csv')),('arxiv.html','https://arxiv.org/search/',dict(query=q,searchtype='all',abstracts='hide',order='-announced_date_first',size=50))]:
  raw=query(tag,url,params)
  if not raw:continue
  try:
   if tag.startswith('datacite'):
    obj=json.loads(raw);out['datacite']=dict(n=obj['meta']['total'],items=[[x['id'],x['attributes']['titles'][0]['title']]for x in obj['data']])
   elif tag.startswith('zenodo'):
    obj=json.loads(raw)['hits'];out['zenodo']=dict(n=obj['total'],items=[[x['id'],x['metadata']['title']]for x in obj['hits']])
   elif tag.startswith('nasa'):out['toi']=list(csv.DictReader(raw.decode().splitlines()))
   elif tag.startswith('arxiv'):
    soup=BeautifulSoup(raw,'html.parser');out['arxiv']=[x.get_text(' ',strip=True)for x in soup.select('li.arxiv-result .title')]
    out['arxiv_message']=' '.join(soup.get_text(' ',strip=True).split())[:300]
  except Exception as e:out[tag+'_error']=repr(e)[:110]
 save(BASE/f'{n}.json',out)
 print(n,out['status'],out.get('fop_fields'),out.get('names'),flush=True)
if __name__=='__main__':
 terms=aliases()
 for n,d in terms.items():live(n,d)
 archive(terms)
