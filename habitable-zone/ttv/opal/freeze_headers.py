"""Create/verify the earlier, *metadata-only* boundary commitment. No network imports."""
from pathlib import Path
from collections import Counter
import sys,csv,json,gzip,io,hashlib,datetime,re,zipfile
import xml.etree.ElementTree as ET
from proof import prove
D=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
digest=lambda p:sha(Path(p).read_bytes())
load=lambda p:json.loads(Path(p).read_text())
def save(p,v):
 with p.open('x')as f:print(json.dumps(v,indent=1,allow_nan=False),file=f)
def rows(p):
 with p.open()as f:return list(csv.DictReader(f))
def keyed(p):return {r['KIC']:r for r in rows(p)}
def table(p,r):
 with p.open('x')as f:
  q=csv.DictWriter(f,fieldnames=list(r[0]));q.writeheader();q.writerows(r)
SEAL="""MASK_PLAN.md static.py colors.json colors.tsv.gz inventory.py residual.csv.gz guards.json geometry.py preflight.csv
survey_metadata.py identity.py pairs.csv alignment.py retry.py ids.py cones.json identity.csv shield.py shield.json shield.csv
objects.py inventory.csv scene.py metadata.csv vet.csv near.json model.json catalogs.py gaia_lookup.json vet_prior.py
prior_calendar.json sources.json catalogs.zip header_reader.py proof.py proof.json headers.csv mask_run.py freeze_headers.py""".split()
def sources():
 ref={}
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for folder in ['objects','static']:
   for p in sorted((D/folder).glob('*.meta.json')):
    k=str(p.relative_to(D)).removesuffix('.meta.json');v=load(p);b=(D/k).read_bytes()
    assert sha(b)==v['sha256']and not v['url'].endswith('.fits')
    z.writestr(k,b);ref[k]=v
 save(D/'sources.json',ref)
def inventory(root):
 meta=load(root/'sources.json')
 assert len(meta)==38+21
 cloud={}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  assert set(z.namelist())==set(meta)
  for k,v in meta.items():
   b=z.read(k);assert sha(b)==v['sha256']and len(b)==v['bytes']
   if not k.startswith('objects/'):continue
   assert v['url']=='https://stpubdata.s3.amazonaws.com/' and v['params']['list-type']=='2'
   r=ET.fromstring(b);assert r.findtext('{*}IsTruncated')=='false'
   assert r.findtext('{*}Prefix')==v['params']['prefix']
   for x in r.findall('{*}Contents'):
    a=x.findtext('{*}Key')
    if not a.endswith('_llc.fits'):continue
    assert a not in cloud
    cloud[a]=(int(x.findtext('{*}Size')),x.findtext('{*}ETag').strip('"'),v['sha256'])
 inv={}
 for v in rows(root/'inventory.csv'):
  a=(v['KIC'],int(v['q']));assert a not in inv and 1<=a[1]<=17
  assert cloud[v['key']]==(int(v['bytes']),v['etag'],v['source'])
  mid=a[0].zfill(9);assert re.fullmatch(f'kepler/public/lightcurves/{mid[:4]}/{mid}/kplr{mid}-[0-9]{{13}}_llc[.]fits',v['key'])
  inv[a]=v
 assert len(inv)==363 and len({v['key']for v in inv.values()})==363
 return inv
HOSTS={'5615394':'5529047','9581740':'9581662','12784248':'','10273058':'','5855479':'','8611599':''}
def build(root):
 inv=inventory(root);guard=keyed(root/'shield.csv');info=keyed(root/'metadata.csv');review=keyed(root/'vet.csv')
 assert len(guard)==len(review)==25 and len(info)==38
 assert sha(gzip.decompress((root/'colors.tsv.gz').read_bytes()))==load(root/'colors.json')['sha256']
 flags=load(root/'shield.json')['inputs'];assert len(flags)==115
 for p,n in [('kepler',5824),('temper',13089)]:
  r=flags['PROJECT/astra-exoplanets/habitable-zone/'+p+'/roster.csv.gz']
  assert r['rows']==r['ncoords']==n and r['kind']=='adjacent'
 assert flags['PROJECT/astra-exoplanets/habitable-zone/frontier/stars.csv.gz']['rows']==14718
 pm=load(root/'prior_calendar.json')
 assert not pm['opened']and not any(pm['known'].values())
 for k,row in info.items():
  assert {i for i in range(1,18)if(k,i)in inv}=={i+1 for i,u in enumerate(row['quarters'])if u=='1'}
 summary=load(root/'gaia_lookup.json')
 assert all(v['success']==v['requested']for v in summary.values())
 for n in ('vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates'):
  assert not summary[n]['rows']and len(summary[n]['success'])==19
 bad={z['KIC']for z in summary['gaia_source']['rows']if float(z['rv_renormalised_gof']or 0.)>4.}
 assert bad=={'5122206'}and {k:u['peer']for k,u in review.items()if not u['flags']and k not in bad}==HOSTS
 out=[]
 for k,j in HOSTS.items():
  a=guard[k];v=review[k]
  assert not int(a['conflict'])and float(a['adjacent'])>60 and float(a['next_kepler'])>125
  assert float(a['peer'])>122 and float(a['other'])>400 and float(a['timing'])>180 and float(a['kepler'])>120
  assert float(v['all_hi'])>float(v['all_lo'])and float(v['flux'])<=.1 and float(v['dG6'])>=5
  assert float(v['peer_min'])>60 and float(v['minDX'])>14
  if not j:assert float(a['adjacent'])>125
  for z in [k]+([j]if j else []):
   u=info[z];assert not u['flags']and float(u['agreement'])<.15 and float(u['kepmag'])>=12
   assert u['pmra']and u['pmdec']and float(u['bright9'])>=180 and float(u['bright12'])>=35
  qs=[q for q in range(1,18)if(k,q)in inv]
  assert qs==list(map(int,v['qset'].split()))
  t=set(map(int,v['earlier_t'].split()));u=set(map(int,v['earlier_v'].split()))
  assert t and u and not t&u and (t|u)==set(qs)
  if j:
   assert all((j,q)in inv for q in qs)
   assert t<=set(map(int,pm['earlier'][j]['train'].split()))and u<=set(map(int,pm['earlier'][j]['test'].split()))
  for q in qs:
   out.append(dict(pair=k,role='new_geometry',**inv[k,q]))
   if j:out.append(dict(pair=k,role='prior_geometry',**inv[j,q]))
 assert len(out)==len(set(t['key']for t in out))==29 and sum(t['role']=='new_geometry'for t in out)==21
 return out
def verify(root=D):
 assert __debug__
 v=load(root/'mask_lock.json');assert set(v['sealed'])==set(SEAL)
 for n,h in v['sealed'].items():assert digest(root/n)==h,n
 h=digest(root/'mask_lock.json');assert (root/'mask_lock.sha256').read_text()==h+'  mask_lock.json\n'
 assert load(root/'proof.json')==prove()
 assert build(root)==rows(root/'headers.csv')
 return h
def seal():
 assert __debug__
 for a in ('mask_lock.json','mask_lock.sha256','mask_release.json','ranges','derived','train','test'):assert not (D/a).exists()
 if not (D/'catalogs.zip').exists():sources()
 if not (D/'proof.json').exists():save(D/'proof.json',prove())
 out=build(D)
 if not (D/'headers.csv').exists():table(D/'headers.csv',out)
 assert rows(D/'headers.csv')==out
 for n in SEAL:assert (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'mask_lock.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Kepler six hosts, two protected peers. Only mandatory FITS header ranges of 29 specific objects once verified remotely. No table or image payload permitted. No measurement release.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'mask_lock.sha256').open('x')as f:print(digest(D/'mask_lock.json')+'  mask_lock.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'mask_lock.json')['utc'])
