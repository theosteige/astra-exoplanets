"""Static TESS visibility and photometric estimate for KIC 8172100 only."""
from pathlib import Path
import requests,hashlib,json,csv,datetime,os
D=Path(__file__).resolve().parent
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(p):return json.loads(Path(p).read_text())
def get(name,url,params):
 path=D/(name+'.json')
 if path.is_file():return read(path)
 v=requests.get(url,params=params,timeout=(8.,35.),allow_redirects=False);v.raise_for_status();raw=v.content
 assert len(raw)<100_000 and b'SIMPLE  ='not in raw
 q=dict(url=v.url,sha256=hashlib.sha256(raw).hexdigest(),n=len(raw),time=utc(),body=raw.decode())
 with path.open('x')as f:json.dump(q,f,indent=1)
 return q
if __name__=='__main__':
 row=next(v for v in csv.DictReader((D.parent/'elongated/roster.csv').open())if v['KIC']=='8172100')
 a=get('tesscut','https://mast.stsci.edu/tesscut/api/v0.1/sector',dict(ra=row['ra16'],dec=row['dec16']))
 print(a['body'])
 b=get('tic','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',{'-source':'IV/39/tic82','TIC':row['TIC'],'-out':'TIC,GAIA,RAJ2000,DEJ2000,Tmag,e_Tmag,Teff,Rad,Mass','-out.max':4})
 print(b['body'][-450:])
