"""Role partition built solely from static catalog and aperture eligibility. No measurements."""
from pathlib import Path
import csv,io,gzip,itertools,math,hashlib,json,collections
from projection import project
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
def items(s):return sorted(map(int,s.split()))
def partition():
 slots={(r['KIC'],int(r['q'])):r for r in rows(D/'inventory.csv')}
 pixel={(r['KIC'],int(r['q'])):r for r in rows(D/'pixel_inventory.csv')}
 parent=json.loads(gzip.decompress((D/'receipt.json.gz').read_bytes()))
 ceiling=index('object_scope.csv');assert len(ceiling)==22 and ceiling.keys()==parent.keys()
 elig=index('eligible.csv')
 stats=index('pairs.csv')
 gs=index('spatial/pairs.csv')
 iv=index('spatial/screen.csv')
 geo=index('spatial/wave1/surviving.csv')
 assert set(geo).isdisjoint(index('spatial/wave2/surviving.csv'))
 geo.update(index('spatial/wave2/surviving.csv'))
 assert not geo['5597604']['D']and not geo['5597604']['H']
 co=index('control_catalog.csv')
 listed=rows(D/'control_planets.csv')
 assert len(listed)==8 and len(co)==3 and all(z['koi_disposition']=='CONFIRMED'for z in listed)
 controls=[q for q in listed if q['kepler_name']==co[q['kepid']]['reference']];assert len(controls)==3
 masks=[dict(kepid=r['kepid'],label=r['kepler_name'],source='DR25',period=r['koi_period'],epoch=r['koi_time0bk'],hours=r['koi_duration'],halfwidth_days=.04+float(r['koi_duration'])/24.,mode='hard')for r in listed]
 save(D/'controls.csv',controls);save(D/'masks.csv',masks)
 out=[];files=[];dispositions=[];ledger={}
 for k,floor in ceiling.items():
  source=floor['origin']
  is_control=source=='spent'
  assert is_control==(k in co)
  science=not is_control
  bail=[]
  if is_control:
   f=co[k];v={};marker=co[k]['reference']
   a=next(x for x in controls if x['kepid']==k)
   p=float(a['koi_period'])
   low=min(float(f['hzmin']),p/1.22);high=max(float(f['hzmax']),p*1.22)
   train=items(f['train']);test=[]
  else:
   if source=='isolated':
    f=stats[k];v=elig[k];train=items(v['train']);test=items(v['test'])
    assert float(v['closest_active'])>125.
   else:
    assert source in ['wave1','wave2']
    f=gs[k];v=iv[k];g=geo[k]
    if g['planned']!=g['received']:bail.append('incomplete')
    train=items(g['D']);test=items(g['H'])
   assert v['ranked']=='1'and not v['preflight']
   low=float(v['lo']);high=float(v['hi']);marker=''
   if len(train)<8 or len(test)<3:bail.append('calendar')
  for j in train+test:
   if (k,j)not in slots or (k,j)not in pixel:bail.append('missing-product-key')
  if set(train)&set(parent[k]['missing']):bail.append('prior-D-unavailable')
  if k in read(D/'static_exclusions.json')['veto']:bail.append('prior-or-field')
  if is_control:assert not bail
  d=' '.join(map(str,train));h=' '.join(map(str,test))
  dispositions.append(dict(KIC=k,source=source,approved=int(not bail),attempted_D=d,attempted_H=h,reason=' '.join(sorted(set(bail)))))
  if bail:continue
  active=project(parent[k],train,test)
  ledger[k]=active
  meta={v['QUARTER']:v for v in active['records']};assert set(meta)==set(train)
  for role,quarters in [('train',train),('test',test)]:
   for q in quarters:
    o=slots[k,q];tp=pixel[k,q]
    files.append(dict(KIC=k,quarter=q,role=role,key=o['key'],expected=o['bytes'],etag=o['etag'],seen_sha=meta[q]['sha256']if role=='train'else'',tpf_key=tp['key']))
  t=dict(index=len(out)+1,KIC=k,science=int(science),control=marker,variability=0,survey=parent[k]['survey'],source=source,TIC=v.get('TIC',''),GaiaDR3=v.get('GaiaDR3',''),tm=f['tm_designation'],ra=f['ra'],dec=f['dec'],T=f['Teff'],R=f['Rad'],M=f['Mass'],L=f['lum'],Rscale=1.,kepmag=f['kepmag'],ruwe=f['RUWE'],tess_flag='control'if is_control else v['TESS_prior'],P=f['prv'],End=f['pem'],all_lo=f['prv'],all_hi=f['pem'],pmin=low,pmax=high,periods=' '.join(m['period']for m in masks if m['kepid']==k),train=d,test=h,z1=f['z1'],td=f['td'],rrms3=f['rrmscdpp03p0'])
  out.append(t)
 save(D/'dispositions.csv',dispositions);save(D/'roster.csv',out);save(D/'roles.csv.gz',files)
 (D/'ledger.json.gz').write_bytes(gzip.compress(json.dumps(ledger,separators=(',',':')).encode(),mtime=0))
 v=dict(science=sum(r['science']for r in out),controls=len(controls),TESS_overlap_science=sum(int(r['tess_flag'])for r in out if r['science']),known_controls_retrospective=True,notes='No H for three published calibration stars in this D allocation. Only previously evaluated Kepler D quarters may be replayed.')
 for role in ['train','test']:
  a=[f for f in files if f['role']==role];v[role]=dict(count=len(a),bytes=sum(int(f['expected'])for f in a))
 v['partial_stars']=[k for k,r in ledger.items()if r['partial']]
 v['origin']=dict(collections.Counter(r['source']for r in out))
 (D/'summary.json').write_text(json.dumps(v,indent=1)+'\n')
 print(v)
if __name__=='__main__':partition()

