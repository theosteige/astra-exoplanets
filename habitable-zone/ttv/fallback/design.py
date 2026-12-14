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

def partition():
 slots={(r['KIC'],int(r['q'])):r for r in rows(D/'inventory.csv')}
 pixel={(r['KIC'],int(r['q'])):r for r in rows(D/'pixel_inventory.csv')}
 ledger=json.loads(gzip.decompress((D/'receipt.json.gz').read_bytes()))
 v=index('screen.csv');g=index('identity.csv');co=index('control_catalog.csv')
 listed=rows(D/'control_planets.csv');assert len(listed)==9 and all(z['koi_disposition']=='CONFIRMED'for z in listed)
 controls=[q for q in listed if q['kepler_name']==co[q['kepid']]['reference']];assert len(controls)==4
 masks=[dict(kepid=r['kepid'],label=r['kepler_name'],source='DR25',period=r['koi_period'],epoch=r['koi_time0bk'],hours=r['koi_duration'],halfwidth_days=.04+float(r['koi_duration'])/24.,mode='hard')for r in listed]
 save(D/'controls.csv',controls);save(D/'masks.csv',masks)
 pool=list(co)+[k for k,z in v.items()if z['ranked']=='1']
 assert len(pool)==34 and set(pool)==set(ledger)
 out=[];files=[];rec=index('receipt.csv')
 for k in pool:
  f=co.get(k)or g[k];is_control=k in co;variable=k=='7341653'
  science=not is_control and not variable
  if is_control:
   marker=co[k]['reference'];a=next(x for x in controls if x['kepid']==k)
   # Widen only retrieval controls to cover ±22% about the known orbit.
   # Kepler-438 b is outside the nominal Berger optimistic HZ.
   p=float(a['koi_period']);low=min(float(f['hzmin']),p/1.22);high=max(float(f['hzmax']),p*1.22)
  else:low=float(v[k]['lo']);high=float(v[k]['hi']);marker=''
  train=list(map(int,f['train'].split()));assert set(train)==set(ledger[k]['train'])and not ledger[k]['missing']
  test=list(map(int,f['test'].split()))if science else[]
  assert not (set(train)&set(test))and set(test)<=set(ledger[k]['test'])
  meta={q['QUARTER']:q for q in ledger[k]['records']};assert set(meta)==set(train)
  for role,quarters in [('train',train),('test',test)]:
   for q in quarters:
    o=slots[k,q];tp=pixel[k,q]
    files.append(dict(KIC=k,quarter=q,role=role,key=o['key'],expected=o['bytes'],etag=o['etag'],seen_sha=meta[q]['sha256']if role=='train'else'',tpf_key=tp['key']))
  t=dict(index=len(out)+1,KIC=k,science=int(science),control=marker,variability=int(variable),survey='kepler',TIC=f.get('TIC',''),GaiaDR3=f.get('GaiaDR3',''),tm=f['tm_designation'],ra=f['ra'],dec=f['dec'],T=f['Teff'],R=f['Rad'],M=f['Mass'],L=f['lum'],Rscale=1.,kepmag=f['kepmag'],ruwe=f['RUWE'],tess_flag='control'if is_control else v[k]['TESS_prior'],P=f['prv'],End=f['pem'],all_lo=f['prv'],all_hi=f['pem'],pmin=low,pmax=high,periods=' '.join(m['period']for m in masks if m['kepid']==k),train=' '.join(map(str,train)),test=' '.join(map(str,test)),z1=f['z1'],td=f['td'],rrms3=f['rrmscdpp03p0'])
  out.append(t)
 save(D/'roster.csv',out);save(D/'roles.csv.gz',files)
 (D/'ledger.json.gz').write_bytes((D/'receipt.json.gz').read_bytes())
 d=dict(science=sum(r['science']for r in out),controls=len(controls),variability=sum(r['variability']for r in out),TESS_overlap_science=sum(int(r['tess_flag'])for r in out if r['science']),known_controls_retrospective=True,notes='No H for four published control stars or KIC 7341653. No new exposures outside Kepler D approved original assignments.')
 for role in ['train','test']:
  a=[f for f in files if f['role']==role];d[role]=dict(count=len(a),bytes=sum(int(f['expected'])for f in a))
 d['old_npz_bytes']=sum(r['bytes']for r in ledger.values())
 (D/'summary.json').write_text(json.dumps(d,indent=1)+'\n');print(d)
if __name__=='__main__':partition()
