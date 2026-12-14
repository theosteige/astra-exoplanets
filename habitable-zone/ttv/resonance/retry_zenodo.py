"""Retry only the identical public metadata query after timeout."""
from metadata_fetch import *
from prior_live import live
import json
def retry(k):
 base=WORK/'prior'/str(k);src=load(WORK/'local.json')['terms'][str(k)]
 query=' OR '.join('"'+a+'"'for a in src if a!=str(k))
 name='zenodo.json';f=base/name
 if not f.exists():
  start=utc()
  with requests.get('https://zenodo.org/api/records',params=dict(q=query,size=25),timeout=(9,120),stream=True)as r:
   r.raise_for_status();b=b''
   for x in r.iter_content(32000):
    b+=x;assert len(b)<4000000
   print('results',json.loads(b)['hits']['total'],flush=True)
   f.write_bytes(b);save(base/(name+'.meta.json'),dict(url=r.url,requested=start,received=utc(),n=len(b),sha256=sha(b)))
 live(k)
if __name__=='__main__':retry(12066569)
