"""Offline verification of all structural aperture boundaries, inherited roles and detector exclusions.

The original two commitments and the later disk-only amendment attest the underlying inputs.
The original detector.py scripts reproduce full comparisons against public astrometry in those
commitments. This verifier recomputes each rectangle, time boundary and quarter disposition.
"""
from pathlib import Path
from collections import Counter,defaultdict
import csv,datetime,json,math,hashlib,zipfile,sys,shutil,re
import header_reader
ROOT=Path(__file__).resolve().parent
MAP={
 1:('innerguard','ed991065e8dc7c1175705666a3d9ac1c23f3b595f12fbcd4a42c2c92126baf8f','a65aba1ae6c9a36ba863374a2a2cde97b440a2c8',137,71),
 2:('innerguard2','844ebaccc24b24e29f2635b8140203b30b8ceb7f8644785f67e0a62b9ee1c9dc','c30e54f3aae579a7eaf5b93fb6cfdd673c6912b9',136,102)}
ADD='dc6cdc330e539471debfcd79b80c70eefb525a1379fe7cfe6e467d130b146500'
ADD_COMMIT='23604f461e7cf43a173af6c311590292d91629df'
sha=lambda b:hashlib.sha256(b).hexdigest()
def digest(p):return sha(p.read_bytes())
def load(p):return json.loads(p.read_text())
def table(p):
 with p.open()as f:return list(csv.DictReader(f))
def quarters(s):return set(map(int,s.split()))
def copy(i):
 from static_margin import limit
 limit()
 src=ROOT.parent/MAP[i][0];top=ROOT/'spatial';dst=top/('wave'+str(i));dst.mkdir(parents=True,exist_ok=True)
 assert digest(src/'mask_lock.json')==MAP[i][1]
 for n in ['pairs.csv','screen.csv','shield.csv','shield.json','estimates.csv','placement.csv','warning.csv']:
  if not (top/n).is_file():shutil.copyfile(src/n,top/n)
  assert digest(top/n)==load(src/'mask_lock.json')['sealed'][n]
 additions=(['storage_interruption.md','resume_guard.py','metadata_run.log','metadata_resumed.log']if i==1 else ['guard.py','storage.json','storage.sha256','mask_small.py','storage_release.json','pilot.log','continuation.log','priority.json','stops.json','restore_guard.py'])
 if i==2:additions+=['storage_interruption.md']+[q.name for q in sorted(src.glob('resumed_part*.log'))]
 for n in ['mask_lock.json','mask_lock.sha256','mask_release.json','headers.csv','mask_run.py','detector.py','detector.json','requests.jsonl','ranges.zip','comparison.csv','surviving.csv']+additions:
  if not (dst/n).exists():shutil.copyfile(src/n,dst/n)
  assert digest(dst/n)==digest(src/n)
def rect(v):
 pk,tk,k=[b['keywords']for b in v['headers']]
 x=k['CRVAL1P'];y=k['CRVAL2P'];w=k['NAXIS1'];h=k['NAXIS2']
 assert pk['KEPLERID']==tk['KEPLERID']==k['KEPLERID']==int(v['row']['KIC'])
 assert pk['QUARTER']==int(v['row']['q'])and (pk['QUARTER']+2)%4==pk['SEASON']
 assert 0<=x<x+w<=1190 and 0<=y<y+h<=1120
 return x+.5*(w-1),y+.5*(h-1),w,h,pk
def audit(root,i):
 _,key,commit,n,m=MAP[i];top=root/'spatial';d=top/('wave'+str(i))
 assert digest(d/'mask_lock.json')==key
 r=load(d/'mask_release.json');v=load(d/'mask_lock.json')
 assert r['kind']=='headers_only' and r['sha256']==key and r['commit']==commit
 start=r['verified_utc'];assert start>v['utc']
 for name,h in v['sealed'].items():
  for q in (top,d):
   if (q/name).is_file():assert digest(q/name)==h
 assert digest(root/'header_reader.py')==v['sealed']['header_reader.py']
 if i==2:
  x=load(d/'storage.json');r=load(d/'storage_release.json')
  assert ADD==digest(d/'storage.json')==r['sha256'] and ADD_COMMIT==r['commit']
  for k,h in x['hashes'].items():assert digest(d/k)==h
  assert (d/'mask_small.py').read_bytes()==(d/'mask_run.py').read_bytes().replace(b'free>10.5*2**30',b'free>9.3*2**30')
  assert r['verified_utc']>x['utc']>start
  start=r['verified_utc']
 receipt=load(d/'detector.json')
 requests=[json.loads(line)for line in (d/'requests.jsonl').read_text().splitlines()]
 expected=table(d/'headers.csv');assert len(expected)==n and sum(v['role']=='peer_geometry'for v in expected)==m
 keys={v['key']for v in expected};assert len(keys)==n
 assert all(r['status']==206 and r['key']in keys and r['utc']>start for r in requests)
 delta=min(b['monotonic_ns']-a['monotonic_ns']for a,b in zip(requests,requests[1:]))
 assert delta>=1_100_000_000 and len(requests)==receipt['requests']
 requests_by_key=defaultdict(list)
 for rec in requests:requests_by_key[rec['key']].append(rec)
 roles={r['KIC']:r for r in table(top/'pairs.csv')};traces={};observed={};owners={};peer_quarters=set();duplicates=0
 with zipfile.ZipFile(d/'ranges.zip')as z:
  assert len(z.namelist())==len(receipt['inputs'])==n
  for w in expected:
   k,q=w['KIC'],int(w['q']);host=w['pair'];slot=(k,q);row=roles[host]
   assert q in quarters(row[{'H':'test','D':'train'}[w['prior_role']]])
   name=f'{k}_{q:02d}.json';b=z.read(name);assert sha(b)==receipt['inputs'][name]
   a=json.loads(b);assert a['row']==w and a['end']>=a['utc']>=start
   header_reader.verify(w,a['headers'],a['blocks'])
   logs=requests_by_key[w['key']];pre=[r for r in logs if r['utc']<a['utc']]
   ranges=[f"bytes={r['start']}-{r['end']}"for r in a['blocks']]
   if pre:
    if i==1:assert slot==('7917325',11)and len(pre)==3 and [r['bounds']for r in pre]==ranges[:3]
    if i==2:
     stop=next(t for t in load(d/'stops.json')['prefixes']if t['key']==w['key'])
     assert pre==stop['rows']==sum(stop['segments'],[])
     for section in stop['segments']:assert [r['bounds']for r in section]==ranges[:len(section)]
    duplicates+=len(pre)
   assert [r['bounds']for r in logs[len(pre):]]==ranges and logs[-1]['utc']<=a['end']
   assert slot not in observed;observed[slot]=rect(a)
   if k!=host:peer_quarters.add((host,k,q))
 assert duplicates==(3 if i==1 else sum(len(v['rows'])for v in load(d/'stops.json')['prefixes']))and len(peer_quarters)==m
 review=table(d/'comparison.csv');assert len(review)==m
 omitted=defaultdict(set);counts=Counter()
 for rec in review:
  host,k,q=rec['KIC'],rec['peer'],int(rec['q'])
  peer_quarters.remove((host,k,q));counts[host]+=1
  x,y,w,h,p=observed[host,q];u,v2,a,b,o=observed[k,q]
  dx=max(0.,abs(x-u)-(w+a)*.5);dy=max(0.,abs(y-v2)-(h+b)*.5)
  assert abs(dx-float(rec['column']))<1.e-12 and abs(dy-float(rec['row']))<1.e-12 and math.isclose(math.hypot(dx,dy),float(rec['gap']))
  assert int(rec['channel'])==p['CHANNEL'] and int(rec['same'])==int(p['CHANNEL']==o['CHANNEL'])
  if rec['veto']:omitted[host].add(q)
  else:
   assert rec['same']==rec['verified_detector']=='1'and not rec['bleed']and int(rec['cross'])==0
   assert dx>10. and math.hypot(dx,dy)>=8. and abs(float(rec['expected_dx']))>10.+(w+a)*.5 and float(rec['error'])<=3.
 assert not peer_quarters
 Dall=set();Hall=set();final=table(d/'surviving.csv')
 assert set(counts)=={x['KIC']for x in final}
 for r in final:
  k=r['KIC'];assert counts[k]==int(r['received'])==int(r['planned'])
  assert quarters(r['drop'])==omitted[k]
  for label,raw,out in [('D','train',Dall),('H','test',Hall)]:
   keep=quarters(roles[k][raw])-omitted[k]
   assert quarters(r[label])==keep
   out.update((k,q)for q in keep)
 return Dall,Hall,set(observed)
def verify(root=ROOT):
 d,h,w=audit(root,1);s,t,y=audit(root,2)
 assert not w&y and not (d|s)&(h|t)
 return d|s,h|t
if __name__=='__main__':
 if sys.argv[1:]:
  i=int(sys.argv[1]);copy(i);print('D/H/header pairs',list(map(len,audit(ROOT,i))))
 else:print('Combined',list(map(len,verify())))
