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

def masks():
 arch=rows(D/'static/KeplerARCH_20231117.csv');ps=rows(D/'ps.csv')
 ko=rows(D/'kois.csv');tce=rows(D/'tce.csv')
 cuts=[];audit=[]
 def check(a,p,e,h,n):
  p0=float(a['Period']);e0=67.+float(a['Epoch'])
  ratio=round(p/p0);assert ratio in (1,3) and abs(p/p0-ratio)<.002
  delta=max(abs(((e+m*p-e0+.5*p0)%p0-.5*p0)*24.)for m in range(math.floor((120.-e)/p),math.ceil((1600.-e)/p)+1))
  audit.append(dict(KIC=a['KIC'],KOI=a['KOI'],label=n,period=p,epoch=e,hours=h,period_multiple=ratio,drift_h=delta,required_halfwidth_h=delta+.5*h+.25))
  return delta+.5*h+.25
 for a in arch:
  k=a['KIC']
  if k not in index('identities.csv'):continue
  p=float(a['Period']);e=float(a['Epoch'])+67.;d=float(a['tdur'])
  if p<=0:continue
  b=max(1.15*d+.5,.7)
  if p<.5:
   assert a['KOI']=='1843.03';b=.94
  label='K'+a['KOI'].zfill(8)
  for v in ko:
   if v['kepid']==k and v['kepoi_name']==label:
    b=max(b,check(a,float(v['koi_period']),float(v['koi_time0bk']),float(v['koi_duration']),label));label=v['kepler_name']or label
  for v in ps:
   if v['KIC']==k and abs(float(v['pl_orbper'])/p-1.)<.001 and v['pl_tranmid']:
    b=max(b,check(a,float(v['pl_orbper']),float(v['pl_tranmid'])-2454833.,float(v['pl_trandur']),v['pl_name']))
    label=v['pl_name']
  for v in tce:
   if v['kepid']==k and abs(float(v['tce_period'])/p-(3. if p<.5 else 1.))<.001:
    b=max(b,check(a,float(v['tce_period']),float(v['tce_time0bk']),float(v['tce_duration']),'TCE'+v['tce_plnt_num']))
  assert b*2.<24.*p
  cuts.append(dict(kepid=k,label=label,source='ARCH',period=p,epoch=e,hours=d,halfwidth_days=b/24.,mode='periodic_template'if p<.5 else 'hard',ttv=a['TTVflag']))
 assert len(cuts)==len(tce)==9 and len(audit)==len(tce)+len(ko)+sum(bool(v['pl_tranmid'])for v in ps)
 save(D/'masks.csv',cuts);save(D/'arch_match.csv',audit)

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
 v=index('summary.csv');g=index('identity.csv');i=index('identities.csv');receipts=index('receipt.csv')
 slots={(r['KIC'],int(r['q'])):r for r in rows(D/'inventory.csv')}
 pixel={(r['KIC'],int(r['q'])):r for r in rows(D/'pixel_inventory.csv')}
 allrec=json.loads(gzip.decompress((D/'receipt.json.gz').read_bytes()))
 aliases=read(D/'aliases.json')
 candidates=index('pairs.csv');power={v['KIC']:v for v in rows(D/'power.csv')if v['scenario']=='catalog intersection'}
 pool=sorted(power,key=lambda k:-float(power[k]['priority']))
 assert set(pool)==set(aliases)and len(pool)==6
 controls,files,ledger,clocks=assemble_controls();keys=set(pool)
 out=controls.copy()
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
  lo=float(r['pmin']);hi=min(float(p['dataspan'])*.409,float(r['pmax']))
  assert hi>lo>1.
  t=dict(index=len(out)+1,science=1,control='',survey=rec['survey'],**i[k])
  t.update(dr4=aliases[k]['dr4'])
  t.update({a:hdr[a]for a in ['ra','dec','ra16','dec16','pmra','pmdec','kepmag','G','photclass']})
  neighbors=[s for s in rows(D/'field.csv')if s['host']==k and s['science']=='0' and float(s['sep_min'])<6.]
  t.update(T=p['Teff'],R=p['Rad'],M=p['Mass'],L=p['lum'],P=p['prv'],End=p['pem'],all_lo=r['pmin'],all_hi=r['pmax'],flux=r['nominal_dil'],dG6=min((float(y['deltaG'])for y in neighbors),default=99.),tess_flag=1,ruwe=index('cross.csv')[k]['RUWE'])
  warnings={'5080636':'blended_K_band CMD_ambiguous USP','9872283':'DR25_radius candidate','5780930':'DR25_radius','7778621':'DR25_radius crowded','10676014':'bright_neighbor','10454632':'faint_neighbor'}
  t.update(sep_image=3.115 if k=='5080636'else '',sep_lower=r['separation'],Rscale=math.sqrt(float(r['nominal_dil'])),zmin=power[k]['zmin'],zstress=power[k]['zstress'],warnings=warnings[k],exclusions='')
  t.update(nknown=len(per),last=max(per),periods=' '.join(map(str,sorted(set(per)))),pmin=lo,pmax=hi,train=rec['used'],test=rec['available'],missing=rec['missing'],weight=r['weight'],near=0)
  t.update(near=int(any(j for j,g0,z,l,h,c in intervals(t,lo,hi))),interior=0,imaged=p['telescopes'],imaging_comp=r['ao'],gap_probability='',calendar=r['conditional_3'],arch=power[k]['common'])
  out.append(t)
 assert all(set(r)==set(out[0])for r in out),[set(r)^set(out[0])for r in out]
 save(D/'roster.csv',out);save(D/'roles.csv.gz',files)
 (D/'ledger.json.gz').write_bytes(gzip.compress(json.dumps(ledger,separators=(',',':')).encode(),mtime=0))
 masks()
 save(D/'masks.csv',rows(D/'masks.csv')+[dict(z,mode='hard',ttv='')for z in clocks])
 d=dict(selected=len(pool),multi=sum(int(r['nknown'])>=2 for r in out if r['science']==1),near=sum(t['near']for t in out[4:]),cool=sum(float(t['T'])<=4200 for t in out[4:]),control=len(controls),prior_photometry='Only original D from previously assigned programs. No new exposure splits. Four retrospective controls have no active test allocation.',scheduling_only={k:sum(float(power[u][k])for u in pool)for k in ['common','conservative','isotropic','rocky','broad','detect','double','triple','near']})
 for role in ['train','test']:
  a=[f for f in files if f['role']==role];d[role]=dict(count=len(a),bytes=sum(int(f['expected'])for f in a))
 (D/'summary.json').write_text(json.dumps(d,indent=1)+'\n');print(d)
if __name__=='__main__':partition()
