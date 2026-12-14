"""Optional verification of published Kepler inputs used in the completed analysis and raw catalog receipts."""
from reproduce import *
def restore(selection):
 integrity()
 if selection in ['curves','all']:
  from discovery import source
  _,train,test=audit()
  for (k,q),r in train.items():
   assert (k,q) not in test and r['role']=='train'and len(r['seen_sha'])==64
   w,_=source(r,r['seen_sha']);assert w['sha256']==r['seen_sha']
  print('Verified 126 train sources')
 if selection in ['scored','all']:
  from test_lock import verify_test
  from reserve import parse,session
  from discovery import sha
  lock,g=verify_test(D);assert lock==TEST
  wlist=g['8845205'][0]['test']
  assert len(wlist)==4 and {int(x['quarter'])for x in wlist}=={6,9,12,15}
  for x in wlist:
   q=int(x['quarter']);archived=load(D/'tests/8845205'/('q%02d.json'%q))
   assert archived['lock']==lock and not archived.get('unavailable',False)
   url='https://stpubdata.s3.amazonaws.com/'+x['key']
   with session().get(url,stream=True,timeout=(8.,42.),allow_redirects=False)as response:
    assert response.status_code==200
    b=io.BytesIO()
    for block in response.iter_content(65536):
     assert b.tell()+len(block)<=int(x['expected']);b.write(block)
   raw=b.getvalue();assert sha(raw)==archived['sha256']
   z,t,s,p=parse(raw,x)
   assert z['checksums']==3 and z['valid']==archived['valid']
   assert sha(t.tobytes()+s.tobytes()+p.tobytes())==archived['arrays']
  print('Verified the four completed verification files.')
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
  print('Verified 42 public metadata queries')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('selection',nargs='?',default='offline',choices=['offline','curves','scored','catalogs','all'])
 restore(p.parse_args().selection)
