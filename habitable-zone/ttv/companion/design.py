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
 # The newer KOI list uses BJD-2454900. Retain both masks if its timing or duration leaks outside the older window.
 from archive_check import run as derive_epochs
 derive_epochs(keys,masks)
 for r in rows(D/'arch_match.csv'):
  k=r['KIC']
  if k not in keys:continue
  assert int(r['match'])
  z=next(t for t in masks if t['kepid']==k and t['label']==r['ref'])
  diff=float(r['maxdt_h']);dur=float(r['duration'])
  if float(r['mask_fraction'])<.40 and diff+.6*dur<24.*z['halfwidth_days']:continue
  assert ctrl.get(k)!=r['ref']and dur>0.,r
  record(k,'K'+r['designation']+'-2024','ARCH',float(r['period']),float(r['epochBKJD']),dur)
 assert len(control)==len(ctrl) and set(t['kepler_name']for t in control)==set(ctrl.values())
 save(D/'controls.csv',control);save(D/'masks.csv',masks)
 print(len(masks),'distinct public clocks, controls',len(ctrl))
def partition():
 v=index('triage.csv');g=index('identity.csv');i=index('identities.csv');receipts=index('receipt.csv')
 slots={(r['KIC'],int(r['q'])):r for r in rows(D/'inventory.csv')}
 pixel={(r['KIC'],int(r['q'])):r for r in rows(D/'pixel_inventory.csv')}
 allrec=json.loads(gzip.decompress((D/'receipt.json.gz').read_bytes()))
 margins=read(D/'margins.json')
 bad={z['KIC']for z in margins if not z['has_motion']or z['min_sep']<=126.}
 known=rows(D/'kois.csv');ps=rows(D/'ps.csv')
 candidates=index('potential.csv')
 power=index('power.csv')
 fixed={'12121570':'Kepler-1816 b','6435936':'Kepler-705 b','8164257':'Kepler-357 d','10340423':'Kepler-225 c'}
 controls={}
 for k,label in fixed.items():
  t=next(r for r in known if r['kepid']==k and r['kepler_name']==label and r['koi_disposition']=='CONFIRMED')
  controls[k]=dict(candidates[k],kepler_name=label,koi_period=t['koi_period'])
 pool=[k for k in power if k not in bad and not v[k]['flags']]
 sample=[dict(candidates[k],priority=power[k]['priority'])for k in pool[:7]]
 assert len(sample)==7 and pool[:7]==['7907423','9710326','7871954','8890150','2438264','11194032','7439316']
 assert not (set(controls)&(bad|set(pool[:7])))
 assert all(not int(index('shield.csv')[k]['conflict'])for k in set(controls)|set(pool[:7]))
 detail=read(D/'neighbors.json')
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
  lo=.48*pivot if ctrl else float(p['prv'])
  hi=2.12*pivot if ctrl else min(float(p['dataspan'])*.410,float(p['pem']))
  assert hi>lo>1.,(k,lo,hi)
  t=dict(index=n,science=int(not ctrl),control=p['kepler_name']if ctrl else '',survey=rec['survey'],**i[k])
  t.update({a:hdr[a]for a in ['ra','dec','ra16','dec16','pmra','pmdec','kepmag','G','photclass']})
  field=[star['dG'] for star in detail[k]['wide'] if star['sep']<6.]
  total=sum(10.**(-.4*dg) for dg in field)
  t.update(T=p['Teff'],R=p['Rad'],M=p['Mass'],L=p['lum'],P=p['prv'],End=p['pem'],all_lo=r['HZ1'],all_hi=r['HZ2'],flux=total,dG6=min(field+[99.]),tess_flag=r['tess_overlap'],ruwe=p['RUWE'])
  t.update(sep_image=r['sep_image'],sep_lower=r['sep_lower'],Rscale=r['primary_Rscale'],zmin=r['zmin'],zstress=r['zstress'],warnings=r['warnings'],exclusions=r['flags'])
  from engine import intervals
  t.update(nknown=len(per),last=anchor,periods=' '.join(map(str,sorted(set(per)))),pmin=lo,pmax=hi,train=rec['used'],test=rec['available'],missing=rec['missing'],weight=p['priority'],near=0)
  t.update(near=int(any(j for j,g,z,l,h,c in intervals(t,lo,hi))),interior=int(not ctrl and lo*1.22<anchor),imaged=p.get('imaged',''),imaging_comp=p.get('imaging_comp',''),gap_probability=p.get('gap',''),calendar=p.get('sched',''),arch=p.get('arch_min',''))
  out.append(t)
 save(D/'roster.csv',out);save(D/'roles.csv.gz',files)
 build_masks(set(t['KIC']for t in out),{k:r['kepler_name']for k,r in controls.items()})
 d=dict(eligible_science=len(pool),selected=len(sample),multi=sum(t['nknown']>=2 for t in out[4:]),near=sum(t['near']for t in out[4:]),cool=sum(float(t['T'])<=4200 for t in out[4:]),tess=sum(int(t['tess_flag'])for t in out),control=len(controls),prior_photometry='Original training visits only. Previously observed test directions excluded across both prior surveys.',scheduling_only={k:sum(float(power[t['KIC']][k])for t in sample)for k in ['common','conservative','isotropic','rocky','broad','detect','near']})
 for role in ['train','test']:
  a=[f for f in files if f['role']==role];d[role]=dict(count=len(a),bytes=sum(int(f['expected'])for f in a))
 (D/'summary.json').write_text(json.dumps(d,indent=1)+'\n');print(d)
if __name__=='__main__':partition()
