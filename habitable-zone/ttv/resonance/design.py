"""Registered seasonal partitions. No measured photometry or pixel data are read."""
from pathlib import Path
import csv,io,gzip,itertools,math,hashlib,json
D=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(p).hexdigest()
read=lambda p:json.loads(Path(p).read_text())
digest=lambda p:sha(p.read_bytes())
def rows(p):
 with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
def save(p,seq):
 a=io.StringIO();w=csv.DictWriter(a,fieldnames=list(seq[0]));w.writeheader();w.writerows(seq)
 b=a.getvalue().encode();p.write_bytes(gzip.compress(b,mtime=0)if p.suffix=='.gz'else b)
def index(name):return {v['KIC']:v for v in rows(D/name)}
def build_masks(keys,ctrl):
 ko=[v for v in rows(D/'kois.csv')if v['kepid']in keys];ps=[v for v in rows(D/'ps.csv')if v['KIC']in keys]
 tabs=[v for v in rows(D/'tce.csv')if v['kepid']in keys]
 masks=[];control=[]
 def record(k,label,src,p,e,hours):
  assert p>0 and e>0 and hours>0
  masks.append(dict(kepid=k,label=label,source=src,period=p,epoch=e,hours=hours,halfwidth_days=(1.15*hours+.5)/24.))
 for t in ko:
  k=t['kepid'];p,e,h=[float(t['koi_'+n])for n in ['period','time0bk','duration']]
  label=t['kepler_name']or t['kepoi_name']
  record(k,label,'KOI',p,e,h)
  if k in ctrl and label==ctrl[k]:control.append(t)
 for t in ps:
  k=t['KIC'];p=float(t['pl_orbper']);label=t['pl_name']
  if any(t['pl_name']==z['kepler_name']for z in ko):continue
  if any(k==r['kepid']and abs(p/r['period']-1.)<.002 for r in masks):continue
  record(k,label,'PS',p,float(t['pl_tranmid'])-2454833.,float(t['pl_trandur']))
 for t in tabs:
  k=t['kepid'];p,e,h=map(float,[t['tce_period'],t['tce_time0bk'],t['tce_duration']])
  if any(k==r['kepid']and abs(p/r['period']-1.)<.002 for r in masks):continue
  record(k,k+'-'+t['tce_plnt_num'],'TCE',p,e,h)
 assert len(control)==len(ctrl) and set(t['kepler_name']for t in control)==set(ctrl.values())
 save(D/'controls.csv',control);save(D/'masks.csv',masks)
 print(len(masks),'distinct public clocks, controls',len(ctrl))
def partition():
 v=index('vet.csv');g=index('metadata.csv');i=index('identities.csv');receipts=index('receipt.csv')
 slots={(r['KIC'],int(r['q'])):r for r in rows(D/'inventory.csv')}
 pixel={(r['KIC'],int(r['q'])):r for r in rows(D/'pixel_inventory.csv')}
 allrec=json.loads(gzip.decompress((D/'receipt.json.gz').read_bytes()))
 margins=read(D/'margins.json')
 bad={z['KIC']for z in margins if not z['has_motion']or z['min_sep']<=125.}
 known=rows(D/'kois.csv');ps=rows(D/'ps.csv')
 ref=rows(D/'potential_controls.csv')
 def ok(k):
  return k in v and k not in bad and not v[k]['flags']and len(receipts[k]['available'].split())>=2 and len(receipts[k]['used'].split())>=8
 fixed=['9205938','5609593','11669125','11177676','4263293','6442340']
 controls={k:next(z for z in ref if z['KIC']==k)for k in fixed};assert all(map(ok,fixed))
 pool=[r for r in rows(D/'design.csv')if ok(r['KIC'])]
 pool.sort(key=lambda t:-float(t['priority']));sample=pool[:80]
 assert len(sample)==80
 out=[];files=[];totals={}
 for n,p in enumerate(list(controls.values())+sample,1):
  k=p['KIC'];ctrl=k in controls;r=v[k];hdr=g[k];rec=receipts[k]
  train=list(map(int,rec['used'].split()));test=list(map(int,rec['available'].split()))
  assert rec['train']==p['train']and rec['test']==p['test']and rec['survey']==p['survey']
  assert not set(train)&set(test)
  ep={u['QUARTER']:u for u in allrec[k]['records']}
  for role,qs in [('train',train),('test',test)]:
   for j in qs:
    t=slots[k,j];img=pixel[k,j]
    files.append(dict(KIC=k,quarter=j,role=role,key=t['key'],expected=t['bytes'],etag=t['etag'],seen_sha=ep[j]['sha256']if role=='train'else'',tpf_key=img['key']))
  planets=[u for u in known if u['kepid']==k and u['koi_disposition']!='FALSE POSITIVE'and (not ctrl or u['kepler_name']!=p['kepler_name'])]
  per=[float(u['koi_period'])for u in planets]
  for u in ps:
   if u['KIC']==k and(not ctrl or u['pl_name']!=p['kepler_name'])and not any(abs(float(u['pl_orbper'])/j-1)<.002 for j in per):per.append(float(u['pl_orbper']))
  anchor=max(per+[0.])
  assert ctrl or anchor>0.
  pivot=float(p['koi_period'])if ctrl else 0.
  lo=.48*pivot if ctrl else max(1.27*anchor,float(r['P']))
  hi=2.12*pivot if ctrl else min(float(p['dataspan'])*.505,float(r['End']))
  assert hi>lo>1.,(k,lo,hi)
  t=dict(index=n,science=int(not ctrl),control=p['kepler_name']if ctrl else '',survey=rec['survey'],**i[k])
  t.update({a:hdr[a]for a in ['ra','dec','ra16','dec16','pmra','pmdec','kepmag','G','ruwe','photclass']})
  t.update({a:r[a]for a in ['T','R','M','L','P','End','all_lo','all_hi','flux','dG6','tess_flag']})
  t.update(nknown=len(per),last=anchor,periods=' '.join(map(str,sorted(set(per)))),pmin=lo,pmax=hi,train=rec['used'],test=rec['available'],missing=rec['missing'],weight=p['priority'],near=int(bool(anchor and any(lo<=ratio*anchor*1.035 and hi>=ratio*anchor*.965 for ratio in [4./3.,1.5,5./3.,2.,2.5,3.]))))
  out.append(t)
 save(D/'roster.csv',out);save(D/'roles.csv.gz',files)
 build_masks(set(t['KIC']for t in out),{k:r['kepler_name']for k,r in controls.items()})
 d=dict(eligible_science=len(pool),selected=len(sample),multi=sum(t['nknown']>=2 for t in out[6:]),near=sum(t['near']for t in out[6:]),cool=sum(float(t['T'])<=4200 for t in out[6:]),tess=sum(int(t['tess_flag'])for t in out),control=len(controls),prior_photometry='Original training visits only. Previously observed test directions excluded across both prior surveys.',scheduling_only={k:sum(float(t[k])for t in sample)for k in ['rank','drank','irank','nrank','geo13','geo16','geo23']})
 for role in ['train','test']:
  a=[f for f in files if f['role']==role];d[role]=dict(count=len(a),bytes=sum(int(f['expected'])for f in a))
 (D/'summary.json').write_text(json.dumps(d,indent=1)+'\n');print(d)
if __name__=='__main__':partition()
