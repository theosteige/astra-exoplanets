"""File presence and HTTP metadata only. No GET request here."""
from stage import *
import re,zipfile,requests
def run():
 ids={r['file_name']for r in base()}
 assert len(ids)==40
 selected={s.encode()for s in ids};paths={}
 match=re.compile(rb"mast:HLSP/(kbonus-bkg/lcs/[^']*/hlsp_kbonus-bkg_kepler_kepler_([^'_]+)_kepler_v1.0_lc.fits)'")
 with zipfile.ZipFile(B/'url_index.zip')as arc:
  for member in arc.namelist():
   for route,key in match.findall(arc.read(member)):
    if key in selected:paths[key.decode()]='https://archive.stsci.edu/hlsps/'+route.decode()
 assert set(paths)==ids
 ses=requests.Session();folder=D/'heads';folder.mkdir(exist_ok=True)
 for k in sorted(ids):
  dest=folder/(k+'.json');url=paths[k]
  if dest.exists():assert load(dest)['url']==url;continue
  try:
   t=stamp()
   with ses.head(url,allow_redirects=False,timeout=(8,29))as r:
    assert r.status_code==200 and not r.content and r.request.method=='HEAD'
    h={n:r.headers[n]for n in ['Content-Length','ETag','Accept-Ranges','Last-Modified']}
    assert int(h['Content-Length'])%2880==0 and h['Accept-Ranges']=='bytes'
    save(dest,dict(method='HEAD',url=url,requested=t,received=stamp(),status=r.status_code,metadata=h))
    print(k,h['Content-Length'],flush=True)
  except Exception as e:print('unavailable',k,repr(e)[:140],flush=True)
if __name__=='__main__':run()
