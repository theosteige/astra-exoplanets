"""Allocate independent train/test quarter tables before any light-curve request."""
from stage import *
import io,itertools
SALT='Kepler-Moderate-Blend-December-2026-B'
def choose(k,qs,duration):
 n=len(qs);nr=max(3,round(.35*n));total=sum(duration[q]for q in qs)
 assert n-nr>=5 and n==len(set(qs))
 def score(t):
  d=set(qs)-set(t);v=set(t)
  value=-10.*abs(sum(duration[q]for q in v)/total-.350)-.45*sum(1 for j in v if j+1 in v)
  value+=.55*len({j%4 for j in v})+.23*len({j%4 for j in d})+.22*(max(t)-min(t))/(max(qs)-min(qs))
  u=int(sha((SALT+repr((k,t))).encode())[:12],16)/16**12
  return value+.36*u
 return set(max(itertools.combinations(sorted(qs)[1:-1],nr),key=score))
def write(path,data):
 out=io.StringIO();w=csv.DictWriter(out,list(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
 b=out.getvalue().encode()
 if path.endswith('.gz'):b=gzip.compress(b,mtime=0)
 (D/path).write_bytes(b)
def prepare():
 assert not (D/'allocation.json').exists()
 ch=[r for r in csv.DictReader((D/'ranking.csv').open())if r['select']=='True'];assert len(ch)==12
 cal={int(k):v for k,v in load(B/'calendar.json').items()};g=load(D/'guards.json')['rows']
 heads={};roster=[];roles=[];s=load(D/'prior/doi_24.json');t=load(D/'prior/batches_12.json');h=load(D/'prior/local.json')['hits']
 assert len(t)==12 and len(h)==12 and len(s)==24
 ps=load(D/'ps1/summary_12.json')
 for i,r in enumerate(sorted(ch,key=lambda v:(v['KIC']!='5689121',float(v['Rlim']))),1):
  k=r['KIC'];control=k=='5689121'
  assert g[k]['ok']and len([n for n in ps[k]if n['sep_x']<4.])==1
  assert bool(t[k]['n'])==bool(h[k])==bool(s['datacite_'+k]['n'])==bool(s['zenodo_'+k]['n'])==control
  head=load(D/'heads'/('kic-%09d.json'%int(k)));heads[k]=head;m=head['metadata']
  assert head['method']=='HEAD'and head['status']==200 and m['Accept-Ranges']=='bytes'
  msk=r['mask'];qs=[q for q,c in enumerate(msk)if c=='1'];assert not 0 in qs and len(qs)==int(r['nq'])
  reserve=choose(k,qs,cal);tag='control'if control else('strict'if r['secure4']=='True'else'extension')
  lo=.73*min(float(r['venus']),float(r['rv']));hi=1.17*max(float(r['mars']),float(r['em']))
  if control:lo,hi=5.,135.
  roster.append(dict(r,index=i,group=k,category=tag,pmin=lo,pmax=hi,train=' '.join(str(q)for q in qs if q not in reserve),test=' '.join(map(str,sorted(reserve)))))
  for q in qs:roles.append(dict(KIC=k,source_id=r['source_id'],quarter=q,role='test'if q in reserve else'train',key=k,expected=int(m['Content-Length']),etag=m['ETag'],url=head['url']))
 write('roster.csv',roster);write('roles.csv.gz',roles)
 write('published.csv',[dict(kepid='5689121',kepler_name='KIC 5689121 signal',period=13.769465,source='https://doi.org/10.5281/zenodo.25166568',reported='https://doi.org/10.5281/zenodo.23325261')])
 save(D/'heads.json',heads)
 objects=[p for sub in ['labels','gaia','ps1','heads','prior']for p in sorted((D/sub).iterdir())if p.is_file()and p.suffix in ['.csv','.json','.tsv']]
 extra=[B/p for p in ['study.csv.gz','red.csv.gz','calendar.json','guards.json','power.py','roster.csv','url_index.zip','public_meta.py','matches.py','modern.py']]
 save(D/'sources.json',dict(local={str(p.relative_to(D)):digest(p)for p in objects},bonus={str(p.relative_to(B)):digest(p)for p in extra}))
 for label in ['strict','extension','control']:
  ids={v['KIC']for v in roster if v['category']==label};print(label,len(ids),Counter(r['role']for r in roles if r['KIC']in ids))
 print(len(roles),Counter(r['role']for r in roles))
if __name__=='__main__':prepare()
