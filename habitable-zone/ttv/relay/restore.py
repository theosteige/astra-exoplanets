"""Optional verification of exact published Kepler inputs and raw catalog receipts."""
from reproduce import *
def restore(selection):
 manifest=integrity()
 if selection in ['curves','all']:
  from discovery import source
  _,train,test=audit()
  for (k,q),r in train.items():
   assert (k,q) not in test and r['role']=='train'and len(r['seen_sha'])==64
   w,_=source(r,r['seen_sha']);assert w['sha256']==r['seen_sha']
  print('Verified 120 train sources')
 if selection=='released' or (selection=='all' and manifest['opened']):
  assert manifest['opened'],'No released test data'
  from reserve import parse,session
  from test_lock import verify_test
  h,a=verify_test(D);assert h==manifest['replication']
  n=0
  for k,rr in a.items():
   for record in rr:
    p=D/'tests'/str(k)/('q%02d.json'%int(record['quarter']));v=load(p)
    if v.get('unavailable'):continue
    url=v['url'];assert url in ('https://stpubdata.s3.amazonaws.com/'+record['key'],'https://archive.stsci.edu/missions/kepler/'+record['key'].split('/public/',1)[1])
    with session().get(url,timeout=(8.,42.),stream=True,allow_redirects=False)as reply:
     assert reply.status_code==200
     buf=io.BytesIO()
     for b in reply.iter_content(65536):
      assert buf.tell()+len(b)<=int(record['expected'])
      buf.write(b)
    raw=buf.getvalue();assert hashlib.sha256(raw).hexdigest()==v['sha256']
    meta,t,s,f=parse(raw,record)
    assert hashlib.sha256(t.tobytes()+s.tobytes()+f.tobytes()).hexdigest()==v['arrays']
    n+=1
  print('Reverified',n,'released inputs')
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
 p=argparse.ArgumentParser();p.add_argument('selection',nargs='?',default='offline',choices=['offline','curves','released','catalogs','all'])
 restore(p.parse_args().selection)
