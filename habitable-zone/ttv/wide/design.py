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
def build_masks(keys):
 ko=[v for v in rows(D/'kois.csv')if v['kepid']in keys];ps=[v for v in rows(D/'ps.csv')if v['KIC']in keys]
 tabs=[v for v in rows(D/'tce.csv')if v['kepid']in keys]
 masks=[];control=[]
 def record(k,label,src,p,e,hours):
  assert p>0 and e>0 and hours>0
  pad=2.5*hours+1. if k in {'7603200','7700622'}else 1.15*hours+.5
  masks.append(dict(kepid=k,label=label,source=src,period=p,epoch=e,hours=hours,halfwidth_days=pad/24.))
 for t in ko:
  k=t['kepid'];p,e,h=[float(t['koi_'+n])for n in ['period','time0bk','duration']]
  label=t['kepler_name']or t['kepoi_name']
  record(k,label,'KOI',p,e,h)

 for t in ps:
  k=t['KIC'];p=float(t['pl_orbper']);label=t['pl_name']
  if label=='Kepler-138 e':
   assert k=='7603200'and not t['pl_tranmid']and not t['pl_trandur']and p==38.23
   continue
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
  assert dur>0.,r
  record(k,'K'+r['designation']+'-2024','ARCH',float(r['period']),float(r['epochBKJD']),dur)
 return masks
def assemble_controls():
 base=D.parent/'resonance/portable'
 manifest=read(base/'resonance_manifest.json')
 assert manifest['allocation']=='e8dfede481d3e9b8030575dbd4af21e41bc3732c7b90cb8f89f49e2fe167da99'
 kics=['9205938','5609593','11669125','11177676']
 files=['roster.csv','receipt.json.gz','roles.csv.gz','controls.csv','masks.csv']
 for n in files:assert digest(base/n)==manifest['files'][n]
 controls=[q for q in rows(base/'roster.csv')if q['KIC']in kics]
 assert [q['KIC']for q in controls]==kics
 # The earlier control tests are spent. They cannot be used by this study.
 for q in controls:
  assert q['science']=='0'and q['control'].startswith('Kepler-')
  q.update(test='',Rscale=1.,sep_image='',sep_lower='',zmin='',zstress='',warnings='retrospective_control',exclusions='',interior=0,imaged='',imaging_comp='',gap_probability='',calendar='',arch='')
 catalog=json.loads(gzip.decompress((base/'receipt.json.gz').read_bytes()))
 history={k:catalog[k]for k in kics}
 inputs=[q for q in rows(base/'roles.csv.gz')if q['KIC']in kics and q['role']=='train']
 assert len(inputs)==48
 planets=[v for v in rows(base/'controls.csv')if v['kepid']in kics]
 clocks=[v for v in rows(base/'masks.csv')if v['kepid']in kics]
 assert len(planets)==4
 for item in inputs:
  k=item['KIC'];j=int(item['quarter'])
  assert j in history[k]['train']and j not in history[k]['test']
  assert item['seen_sha']==next(v['sha256']for v in history[k]['records']if v['QUARTER']==j)
 save(D/'controls.csv',planets)
 origin=dict(manifest=digest(base/'resonance_manifest.json'),allocation=manifest['allocation'],remote=manifest['remote_discovery'],files={n:manifest['files'][n]for n in files},roles=inputs,known=controls,products={k:manifest['files'][f'derived/{k}.npz']for k in kics})
 (D/'control_origin.json').write_text(json.dumps(origin,indent=1)+'\n')
 return controls,inputs,history,clocks
def partition():
 from engine import intervals
 v=index('triage.csv');g=index('identity.csv');i=index('identities.csv');receipts=index('receipt.csv')
 slots={(r['KIC'],int(r['q'])):r for r in rows(D/'inventory.csv')}
 pixel={(r['KIC'],int(r['q'])):r for r in rows(D/'pixel_inventory.csv')}
 allrec=json.loads(gzip.decompress((D/'receipt.json.gz').read_bytes()))
 aliases=read(D/'aliases.json')
 candidates=index('potential.csv');power=index('power.csv')
 pool=[k for k in power if not power[k]['flags']]
 assert set(pool)==set(aliases)and len(pool)==10
 controls,files,ledger,clocks=assemble_controls();keys=set(pool)
 out=controls.copy();detail=read(D/'neighbors.json')
 known=rows(D/'kois.csv');ps=rows(D/'ps.csv')
 assert not keys&set(ledger)
 for k in pool:
  p=candidates[k];r=v[k];hdr=g[k];rec=receipts[k]
  train=list(map(int,rec['used'].split()));test=list(map(int,rec['available'].split()))
  assert rec['train']==p['train']and rec['test']==p['test']and rec['survey']==p['survey']
  assert not set(train)&set(test);ledger[k]=allrec[k]
  ep={u['QUARTER']:u for u in allrec[k]['records']}
  for role,qs in [('train',train),('test',test)]:
   for j in qs:
    t=slots[k,j];img=pixel[k,j]
    files.append(dict(KIC=k,quarter=j,role=role,key=t['key'],expected=t['bytes'],etag=t['etag'],seen_sha=ep[j]['sha256']if role=='train'else'',tpf_key=img['key']))
  planets=[u for u in known if u['kepid']==k and u['koi_disposition']!='FALSE POSITIVE']
  per=[float(u['koi_period'])for u in planets]
  for u in ps:
   if u['KIC']==k and not any(abs(float(u['pl_orbper'])/j-1)<.002 for j in per):per.append(float(u['pl_orbper']))
  lo=float(p['prv']);hi=min(float(p['dataspan'])*.410,float(p['pem']))
  assert hi>lo>1.,(k,lo,hi)
  t=dict(index=len(out)+1,science=1,control='',survey=rec['survey'],**i[k])
  t.update(dr4=aliases[k]['dr4'])
  t.update({a:hdr[a]for a in ['ra','dec','ra16','dec16','pmra','pmdec','kepmag','G','photclass']})
  field=[star['dG']for star in detail[k]['wide']if star['sep']<6.]
  t.update(T=p['Teff'],R=p['Rad'],M=p['Mass'],L=p['lum'],P=p['prv'],End=p['pem'],all_lo=r['HZ1'],all_hi=r['HZ2'],flux=r['field_G_flux'],dG6=min(field+[99.]),tess_flag=r['tess_overlap'],ruwe=p['RUWE'])
  t.update(sep_image=r['sep_image'],sep_lower=r['sep_lower'],Rscale=r['primary_Rscale'],zmin=r['zmin'],zstress=r['zstress'],warnings=r['warnings'],exclusions=r['flags'])
  t.update(nknown=len(per),last=max(per),periods=' '.join(map(str,sorted(set(per)))),pmin=lo,pmax=hi,train=rec['used'],test=rec['available'],missing=rec['missing'],weight=p['rank'],near=0)
  t.update(near=int(any(j for j,g0,z,l,h,c in intervals(t,lo,hi))),interior=0,imaged=p['imaged'],imaging_comp=0,gap_probability=p['gap'],calendar=p['sched'],arch=p['arch_min'])
  out.append(t)
 assert all(set(r)==set(out[0])for r in out),[set(r)^set(out[0])for r in out]
 save(D/'roster.csv',out);save(D/'roles.csv.gz',files)
 (D/'ledger.json.gz').write_bytes(gzip.compress(json.dumps(ledger,separators=(',',':')).encode(),mtime=0))
 save(D/'masks.csv',clocks+build_masks(keys))
 d=dict(selected=len(pool),multi=sum(int(v[k]['Nplan'])>=2 for k in pool),near=sum(t['near']for t in out[4:]),cool=sum(float(t['T'])<=4200 for t in out[4:]),control=len(controls),prior_photometry='Only original D from previously assigned programs. No new exposure splits. Four retrospective controls have no active test allocation.',scheduling_only={k:sum(float(power[u][k])for u in pool)for k in ['common','conservative','isotropic','rocky','broad','detect','double','triple','near']})
 for role in ['train','test']:
  a=[f for f in files if f['role']==role];d[role]=dict(count=len(a),bytes=sum(int(f['expected'])for f in a))
 (D/'summary.json').write_text(json.dumps(d,indent=1)+'\n');print(d)
if __name__=='__main__':partition()
