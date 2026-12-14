"""Check interval-level exposure segregation on the retained signed training ledger."""
from discovery import *
from statistics import median
def validate(star,rows,rec):
 k=int(star['KIC']);m={r['key']:r for r in rows}
 allowed={(r['key'],int(r['quarter']))for r in rows}
 assert set(m)==set(rec['headers']) and rec['allocation']==H and rec['release']==RELEASE
 assert all(r['role']=='train'and int(r['KIC'])==k for r in rows)
 assert len(rec['sources'])==len(allowed)
 nav=set();body=set();withheld=set();merged=set()
 for key,v in rec['headers'].items():
  a=m[key];z=0;total=int(a['expected'])
  for d in v:
   assert d['header']==z and d['header']<d['data']<=d['end']<=total;z=d['end']
   nav.update((key,pos,pos+2879)for pos in range(d['header'],d['data'],2880))
   q=d['quarter'];elem=(key,d['data'],d['end']-1,q)
   if (key,q)in allowed:
    if star['survey']=='apex':assert d['name']=='LIGHTCURVE'
    else:assert d['name']=='LIGHTCURVE_Q'+str(q)
    body.add(elem)
   elif q in map(int,star['test'].split()):withheld.add(elem)
   elif 'STITCH' in d['name']:merged.add(elem)
 assert len(body)==len(rows)
 observed={}
 for x in rec['requests']:
  assert x['status']==206 and len(x['sha256'])==64 and x['received']>=x['requested']>'2026-12-14T03:36:06'
  addr=(x['key'],x['lo'],x['hi'])
  if x['kind']=='Header':assert addr in nav;nav.remove(addr)
  else:
   b=(*addr,x['q']);assert x['kind']=='Quarter'and b in body and b not in withheld|merged
   observed[b]=x['sha256'];body.remove(b)
 assert not nav and not body
 for s in rec['sources']:
  assert s['sha256']==observed.pop((s['key'],s['lo'],s['hi'],s['q']))
 assert not observed
 return dict(unread_quarters=len(withheld),skipped_stitched=len(merged),accepted=len(rec['requests']),network_bytes=sum(x['hi']+1-x['lo']for x in rec['requests']))
def run(disk=D/'derived'):
 r,f=allocation();report=[];combined=[]
 for k,v in r.items():
  p=disk/f'{k}.json'
  rec=load(p)
  z=validate(v,f[k],rec)
  data=list(loaded(k,disk));issues=[];sig=[];nosap=0;kept=0
  for meta,t,s,y in data:
   if len(t)<100 or np.nanmedian(y)<=0:issues.append(meta['q']);continue
   dy=np.diff(y)[np.diff(t)<.021]
   noise=1.e6*1.4826*float(np.median(abs(dy-np.median(dy))))/np.sqrt(2.)/np.median(y)
   sig.append(noise);kept+=len(t)
   if meta['alternate']=='v':nosap+=1
  s1=median(sig)if sig else None
  g=dict(KIC=k,category=v['category'],quarter=len(f[k]),cadences=sum(x['selected']for x in rec['sources']),usable=kept,noise_ppm=s1,reach_model=v['Rlim'],sap_missing=nosap,issues=' '.join(map(str,issues)),**z)
  report.append(g);combined.append(rec)
  print(k,g['quarter'],g['usable'],round(s1 or 0),nosap,g['issues'])
 o=io.StringIO();w=csv.DictWriter(o,list(report[0]));w.writeheader();w.writerows(report)
 b=gzip.compress((''.join(json.dumps(x,separators=(',',':'))+'\n'for x in combined)).encode(),mtime=0)
 for p,payload in [(D/'audit.csv',o.getvalue().encode()),(D/'receipts.jsonl.gz',b)]:
  if p.exists():assert p.read_bytes()==payload
  else:atomic(p,payload)
 print({n:sum(v[n]for v in report)for n in ['quarter','cadences','usable','unread_quarters','skipped_stitched','accepted','network_bytes']},sha(b))
if __name__=='__main__':run()
