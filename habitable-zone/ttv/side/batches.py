"""Supplement individual public API checks with shorter retryable groups."""
from novel import *
def verify():
 o={}
 for k,v in names().items():
  terms=[x for x in v if x.startswith('KIC ') or x.startswith('TIC ') or (x.isdigit()and len(x)>=18)]
  q=' OR '.join('"'+x+'"'for x in terms)
  tag='batch_'+k
  j=fetch(tag+'.json','https://api.datacite.org/dois',{'query':q,'page[size]':15},cap=4_000_000)
  if not j:o[k]=None;continue
  z=json.loads(j);n=z['meta']['total'];rows=[[r['id'],r['attributes']['titles'][0]['title']]for r in z['data']]
  print(k,n,str(rows[:2])[:155],flush=True);o[k]=dict(n=n,query=q,sha256=sha(j),items=rows)
 p=S/('batches_'+str(sum(x is not None for x in o.values()))+'.json')
 if not p.exists():save(p,o)
 else:assert load(p)==o
if __name__=='__main__':verify()
