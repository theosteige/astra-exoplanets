"""Local repository and public DOI identifier screens for prospective directions."""
from stage import *
import metadata,subprocess,bisect
from metadata import fetch
from single_catalog import files,records
S=D/'prior';S.mkdir(exist_ok=True);metadata.P=S
def names():
 terms={};scene={r['KIC']:r for r in load(D/'scenes.json')}
 for r in csv.DictReader((D/'ranking.csv').open()):
  if r['select']!='True':continue
  k=r['KIC'];v=[]
  for t in [k,r['donor']]:v+=[t,'KIC '+t,'KIC'+t]
  for t in [r['TIC'],r['donor_tic']]:v+=[t,'TIC '+t]
  for t in [r['tmass'],r['donor_2mass']]:
   if t:v+=[t,'J'+t]
  v+=[r[t]for t in ['source_id','dr4','gaia2','donor4','donor_gaia2']]
  v+=[z['id']for z in scene[k]['others']if z['distance']<12.]
  terms[k]=list(dict.fromkeys(t for t in v if len(t)>5))
 return terms
def public():
 terms=names()
 hit={};batches={}
 for k,v in terms.items():
  t=[x for x in v if x.startswith('KIC')or x.startswith('TIC')or (x.isdigit()and len(x)>15)or x.startswith('J')]
  q=' OR '.join('"'+x+'"'for x in t)
  for host,url,pr in [('datacite','https://api.datacite.org/dois',{'query':'('+q+')','page[size]':20}),('zenodo','https://zenodo.org/api/records',dict(q=q,size=15))]:
   key=host+'_'+k
   b=fetch(key+'.json',url,pr,cap=5_000_000)
   if not b:hit[key]=None;continue
   if host=='datacite':
    x=json.loads(b);n=x['meta']['total'];rows=[[r['id'],r['attributes']['titles'][0]['title']]for r in x['data']]
   else:
    x=json.loads(b)['hits'];n=x['total'];rows=[[r['id'],r['metadata']['title']]for r in x['hits']]
   hit[key]=dict(n=n,query=q,sha256=sha(b),items=rows)
   print(key,n,str(rows[:2])[:155],flush=True)
 p=S/('doi_'+str(sum(x is not None for x in hit.values()))+'.json')
 if p.exists():assert load(p)==hit
 else:save(p,hit)
def local():
 terms=names();alias={}
 for k,v in terms.items():
  for x in v:alias.setdefault(x.lower().encode(),set()).add(k)
 args=['rg','--no-config','--threads','1','--no-filename','--no-line-number','--text','--byte-offset','-F','-i','-o']
 for k in alias:args+=['-e',k.decode()]
 args+=['-'];hist={};hits={k:[]for k in terms}
 for p in files():
  blob=bytearray();offset=[];ids=[]
  for n,b in records(p):
   offset.append(len(blob));ids.append(n)
   blob.extend(b);blob.extend(b'\n')
  hist[p.name]=dict(sha256=digest(p),objects=len(ids))
  g=subprocess.run(args,input=bytes(blob),stdout=subprocess.PIPE)
  if g.returncode not in (0,1):g.check_returncode()
  for rec in g.stdout.splitlines():
   a,k=rec.split(b':',1);i=int(a);key=k.lower()
   assert blob[i:i+len(k)].lower()==key
   if (i and 48<=blob[i-1]<=57)or 48<=blob[i+len(k)]<=57:continue
   member=ids[bisect.bisect_right(offset,i)-1];obj=[p.name,member,k.decode()]
   for j in alias[key]:
    if obj not in hits[j]:hits[j].append(obj)
  print(p.name,len(ids),sum(map(len,hits.values())),flush=True)
  del blob
 p=S/'local.json';data=dict(terms=terms,sources=hist,hits=hits)
 if p.exists():assert load(p)==data
 else:save(p,data)
 print('Hits',[(k,hits[k][:2])for k in hits if hits[k]])
if __name__=='__main__':public()if '--doi'in sys.argv else local()
