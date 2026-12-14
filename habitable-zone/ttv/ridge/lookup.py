"""Retrieve only public TIC cone catalog metadata. No time series or detector products."""
import csv,os,gzip,json,time,re,hashlib,sys,concurrent.futures,datetime
from pathlib import Path
D=Path(__file__).resolve().parent;H=D.parent/'horizons';S=D.parent.parent
def table(p):
 with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
def sha(b):return hashlib.sha256(b).hexdigest()
def digest(p):return sha(p.read_bytes())
def write(p,j):
 data=(json.dumps(j,indent=1,allow_nan=False)+'\n').encode();p.write_bytes(data)
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def cone(st):
 import requests
 fold=D/'aliases';sid=st['source_id'];p=fold/f'{sid}.json'
 if p.exists():return json.loads(p.read_text())
 url='https://mast.stsci.edu/api/v0/invoke'
 req=dict(service='Mast.Catalogs.Tic.Cone',params={'ra':round(float(st['ra']),8),'dec':round(float(st['dec']),8),'radius':.012},format='json',pagesize=150,page=1)
 for k in range(3):
  try:
   r=requests.get(url,params={'request':json.dumps(req,separators=(',',':'))},timeout=(12,27),headers={'User-Agent':'Nearby-Target-Sky-Checks/1.0'})
   r.raise_for_status();b=r.content;assert len(b)<2e6
   z=r.json();assert z['status']=='COMPLETE'
   found=[{k:a.get(k)for k in ('ID','GAIA','TWOMASS','ra','dec','Tmag','Teff','mass','rad','UCAC','disposition','Vmag','objType','plx','pmRA','pmDEC','e_rad','e_mass','e_Teff','d')}for a in z['data']]
   for a in found:
    if a['TWOMASS']is not None:a['TWOMASS']=a['TWOMASS'].removeprefix('J')
   chosen=[a for a in found if a['TWOMASS']==st['name_2mass']]
   rec=dict(query=r.url,status=r.status_code,utc=stamp(),sha256=sha(b),id=sid,tm=st['name_2mass'],matches=chosen,field=found)
   write(p,rec);return rec
  except Exception as exc:
   print('LOOKUP',sid,k,repr(exc)[:140],flush=True);time.sleep(1.8**k)
 return dict(id=sid,matches=[],field=[])
def run(n):
 plan=table(H/'proposal.csv.gz')[:n];want={r['source_id']:r for r in plan};sources={r['source_id']:r for r in table(H/'stars.csv.gz')if r['source_id']in want};assert len(sources)==n
 (D/'aliases').mkdir(exist_ok=True)
 with concurrent.futures.ThreadPoolExecutor(2)as pool:
  rows=[]
  for j,x in enumerate(pool.map(cone,[sources[i]for i in want]),1):
   if len(x['matches'])==1:rows.append(x)
   if j%20==0 or j==n:print('Resolved',len(rows),'of',j,flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
