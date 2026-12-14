"""Static TESS visibility and photometric estimate for KIC 5780930 only."""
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
 row=next(v for v in csv.DictReader((D.parent/'relay/roster.csv').open())if v['KIC']=='5780930')
 assert row['TIC']=='121660826'
 a=get('tesscut','https://mast.stsci.edu/tesscut/api/v0.1/sector',dict(ra=row['ra16'],dec=row['dec16']))
 print([m['sector']for m in json.loads(a['body'])['results']])
