"""Query ZTF archive and TESS calibrated frame manifest after verifying the discovery freeze."""
from pathlib import Path
import hashlib,requests,datetime,json,re
K=Path('toi5709');H='5fb1ff464e6a709e88d96a94a73dcaa39a472c82d6a6438926df217400b0da09'
def verified():
 f=K/'freeze.json'
 assert hashlib.sha256(f.read_bytes()).hexdigest()==H
 for name,d in json.loads(f.read_bytes())['files'].items():assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==d
def get(q,p=None):
 verified()
 r=requests.get(q,params=p,timeout=(10,140));r.raise_for_status()
 return r.content,dict(url=r.url,sha256=hashlib.sha256(r.content).hexdigest(),time=datetime.datetime.now(datetime.timezone.utc).isoformat(),freeze=H)
if __name__=='__main__':
 for label in ['ztf','s72']:
  try:
   if label=='ztf':
    b,m=get('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',dict(CIRCLE='164.648650 14.62384 0.0017',FORMAT='CSV'))
    print('ztf',len(b),b[:215],flush=True)
    if not b.lstrip().startswith(b'<'):
     (K/'ztf.csv').write_bytes(b)
    (K/'ztf.meta').write_text(json.dumps(m,indent=2))
   else:
    b,m=get('https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_72_ffic.sh')
    ids=sorted(set(s.decode()for s in re.findall(rb'tess(20\d{11})-s0072-4-1-',b)))
    times=[(datetime.datetime.strptime(s,'%Y%j%H%M%S')-datetime.datetime(2014,12,8,12)).total_seconds()/86400. for s in ids]
    gaps=[(x,y) for x,y in zip(times,times[1:]) if y-x>.015]
    m.update(n=len(ids),gaps=gaps,closest=min(times,key=lambda t:abs(t-3266.46)),nwin=sum(abs(t-3266.46)<.085 for t in times))
    (K/'s72_coverage.json').write_text(json.dumps(m,indent=2))
    print('s72',m,flush=True)
  except Exception as e:print(label,str(e)[:230],flush=True)
