"""Public bibliographic searches. Retain article titles, identifiers, query receipts only."""
from single_prior import *
import urllib.parse
L=Q/'lit'
def get(path,url,args,stream):
 t=L/(path+'.json')
 if t.exists():return load(t)
 r=requests.get(url,params=args,timeout=(8,32),headers={'User-Agent':'PublicSurveyResearch/1.0 Public literature screening'})
 r.raise_for_status();b=r.content
 u=dict(utc=utc(),url=r.url,bytes=len(b),response_sha256=sha(b))
 if stream=='arxiv':
  doc=BeautifulSoup(b,'html.parser')
  rows=[]
  for x in doc.select('li.arxiv-result'):
   rows.append([x.select_one('.list-title a')['href'],x.select_one('.title').get_text(' ',strip=True)])
  u['count_page']=len(rows);u['items']=rows
  u['status']='titles'if rows else('none'if 'your query returned no results'in doc.get_text(' ',strip=True).lower()else'unclear')
 elif stream=='datacite':
  j=r.json();u['total']=j['meta']['total'];u['items']=[[x['id'],x['attributes']['titles'][0]['title']]for x in j['data']];u['status']='titles'if u['items']else'none'
 elif stream=='zenodo':
  j=r.json()['hits'];u['total']=j['total'];u['items']=[[x['id'],x['metadata']['title']]for x in j['hits']];u['status']='titles'if u['items']else'none'
 save(t,u);return u
def arxiv(names):
 h={'advanced':'1'}
 for i,k in enumerate(names):
  p=f'terms-{i}-'
  h[p+'operator']='OR'if i else'AND';h[p+'term']=f'"{k}"';h[p+'field']='all'
 h.update({'classification-physics_archives':'all','classification-include_cross_list':'include','date-filter_by':'all_dates','date-date_type':'submitted_date','abstracts':'hide','size':50,'order':'-announced_date_first'})
 return h
def run():
 L.mkdir(exist_ok=True)
 a=load(Q/'alias.json');results={}
 for n,d in a.items():
  names=d['terms'].copy()
  if names[0].startswith('Kepler-'):names.extend([names[0]+' c',names[0]+'c'])
  names.extend([f'KOI-{n}.02'])
  q=' OR '.join('"'+x+'"'for x in names)
  spec=[('arxiv','https://arxiv.org/search/advanced',arxiv(names)),('datacite','https://api.datacite.org/dois',dict(query='('+q+')',**{'page[size]':50,'fields[dois]':'titles'})),('zenodo','https://zenodo.org/api/records',dict(q=q,size=25))]
  results[n]={};st=time.monotonic()
  for k,url,args in spec:
   try:
    v=get(n+'.'+k,url,args,k)
    results[n][k]=[v['status'],len(v['items']),v.get('total')]
   except Exception as e:
    results[n][k]=['error',str(type(e).__name__)];print(n,k,repr(e)[:100],flush=True)
  print(n,results[n],flush=True)
  save(Q/'bibliography.json',results)
  if time.monotonic()-st<3.2:time.sleep(3.3-(time.monotonic()-st))
if __name__=='__main__':run()
