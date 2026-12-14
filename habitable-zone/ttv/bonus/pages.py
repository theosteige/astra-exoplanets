"""Retrieve static MAST collection descriptions. Never request data-product links."""
from pathlib import Path
from urllib.parse import urljoin
import requests,json,hashlib,datetime,re
from bs4 import BeautifulSoup
D=Path(__file__).resolve().parent
stamp=lambda:datetime.datetime.now(datetime.timezone.utc).isoformat()
sha=lambda t:hashlib.sha256(t).hexdigest()
load=lambda p:json.loads(Path(p).read_text())
def save(p,obj):
 with Path(p).open('x')as f:json.dump(obj,f,indent=1);f.write('\n')
def meta(name):
 target=D/(name+'.json')
 if target.exists():return load(target)
 assert name in ['kbonus-bkg','kbonus-apexba']
 url='https://archive.stsci.edu/hlsp/'+name
 req=stamp();r=requests.get(url,timeout=23);r.raise_for_status()
 parsed=BeautifulSoup(r.content,'html.parser');links={}
 for el in parsed.find_all('a',href=True):
  full=urljoin(url,el['href']);tail=full.split('/')[-1]
  if 'hlsp_'in tail and any(key in tail for key in ('cat.','list.','readme','read_me','read-me','.pdf','README','.csv','.txt')):links[tail]=full
 s=dict(requested=req,received=stamp(),url=url,sha256=sha(r.content),length=len(r.content),links=links)
 save(target,s);return s
if __name__=='__main__':
 for tag in ['kbonus-bkg','kbonus-apexba']:
  print(tag,list(meta(tag)['links'].values()))
