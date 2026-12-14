"""Optional public source verification. Only spent discovery/verification files can be downloaded.
In-memory checks only. The default mode verifies local files and prints an inventory.
"""
from reproduce import integrity,D,digest,load,read,audit,verify_test,WHITELIST
import io,json,hashlib,re,sys,urllib.parse,argparse
def hashof(raw):return hashlib.sha256(raw).hexdigest()
def inventory():
 m=integrity()
 rec,t,v=audit();h,cases=verify_test()
 for k,r in rec.items():
  for q in r['sources']:
   yield 'train',k,q['q'],q,t[k,q['q']]
 for k,(c,quarters)in WHITELIST.items():
  for q in quarters:yield 'test',k,q,load(D/f'tests/{k}/q{q:02d}.json'),v[k,q]
def fetch(v):
 import requests
 url=v['url'];u=urllib.parse.urlparse(url)
 assert u.scheme=='https' and u.netloc in {'exofop.ipac.caltech.edu','exoplanetarchive.ipac.caltech.edu','api.datacite.org','zenodo.org','stpubdata.s3.amazonaws.com','archive.stsci.edu'}
 lim=next(v[n]for n in ['expected_bytes','n','bytes']if n in v)
 data=io.BytesIO()
 with requests.get(url,stream=True,timeout=(8.,40.),allow_redirects=False)as r:
  assert r.status_code==200
  for b in r.iter_content(65536):
   assert data.tell()+len(b)<=lim,'archive length has changed'
   data.write(b)
 assert data.tell()==lim and hashof(data.getvalue())==v['sha256'],'public source has changed'
 return data.getvalue()
def stars(rows):
 import numpy as np
 from reserve import parse
 from discovery import loaded,source
 cur=None
 for mode,k,q,v,key in rows:
  assert key['role']==mode and v['url'].endswith(key['key'].split('/public/')[-1])
  assert v['url']in ['https://stpubdata.s3.amazonaws.com/'+key['key'],'https://archive.stsci.edu/missions/kepler/'+key['key'].split('/public/')[-1]]
  if mode=='train':
   info,(t,s,p)=source(key,v['sha256'])
   assert info['selected']==v['selected'] and info['etag']==key['etag'] and info['checksums']==v['checksums']
   t=np.rint(t*1.e6)/1.e6
   if cur!=k:
    bundle={z['q']:(t0,s0,p0)for z,t0,s0,p0 in loaded(k)};cur=k
   expected=bundle[q]
  else:
   raw=fetch(v)
   info,t,s,p=parse(raw,key)
   with np.load(D/f'tests/{k}/q{q:02d}.npz',allow_pickle=False)as a:expected=tuple(a[f]for f in ('t','s','p'))
  assert all(np.array_equal(x,y)for x,y in zip((t,s,p),expected))
  print('Public observation verified against original digest and reduced arrays',mode,k,q,flush=True)
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('mode',choices=['inventory','train','test','prior'],nargs='?',default='inventory')
 p.add_argument('--kic',type=int,help='one released target')
 p.add_argument('--quarter',type=int,help='one released assignment')
 a=p.parse_args();subset=list(inventory())
 if a.mode=='inventory':
  print('Discovery and test counts',[(m,len([n for n in subset if n[0]==m]))for m in ['train','test']]);return
 assert a.kic is not None,'choose a released KIC explicitly'
 if a.mode=='prior':
  assert a.quarter is None
  files=sorted((D/f'prior/{a.kic}').glob('*.meta.json'))
  successful=[v for v,status in load(D/f'prior/{a.kic}/screen.json')['status'].items()if status]
  assert set(files)=={D/f'prior/{a.kic}/{s}.meta.json'for s in successful}
  for f in files:fetch(load(f));print('Exact public catalog response',f.name,flush=True)
  return
 selected=[r for r in subset if r[0]==a.mode and r[1]==a.kic and (a.quarter is None or r[2]==a.quarter)]
 assert selected,'no released observations for this request'
 stars(selected)
if __name__=='__main__':main()
