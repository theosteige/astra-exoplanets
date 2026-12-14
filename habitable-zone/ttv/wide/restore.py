"""Optional verification of published *discovery only* Kepler inputs and raw catalog receipts."""
from reproduce import *
def restore(selection):
 integrity()
 if selection in ['curves','all']:
  from discovery import source
  _,train,test=audit()
  for (k,q),r in train.items():
   assert (k,q) not in test and r['role']=='train'and len(r['seen_sha'])==64
   w,_=source(r,r['seen_sha']);assert w['sha256']==r['seen_sha']
  print('Verified 178 train sources')
 if selection in ['catalogs','all']:
  from urllib.parse import urlparse
  import requests
  allowed={'exofop.ipac.caltech.edu','exoplanetarchive.ipac.caltech.edu','api.datacite.org','zenodo.org'}
  for k,record in load(D/'prior_sources.json').items():
   for name,v in record['receipts'].items():
    parsed=urlparse(v['url'])
    assert parsed.scheme=='https'and parsed.hostname in allowed
    if parsed.hostname=='exofop.ipac.caltech.edu':assert parsed.path=='/tess/target.php'
    with requests.get(v['url'],allow_redirects=False,timeout=(8.,40.),stream=True)as r:
     assert r.status_code==200
     n=0;h=hashlib.sha256()
     for b in r.iter_content(65536):
      n+=len(b);assert n<=v['n'],(k,name,'length changed')
      h.update(b)
     assert n==v['n'] and h.hexdigest()==v['sha256'],(k,name,'upstream metadata changed')
  print('Verified 70 public metadata queries')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('selection',nargs='?',default='offline',choices=['offline','curves','catalogs','all'])
 restore(p.parse_args().selection)
