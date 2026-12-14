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
SEAL="""MASK_PLAN.md listing.py count.json proposal.csv survey_metadata.py identity.py pairs.csv
alignment.py cones.json metadata.csv links.csv guards.py guards.json guards.csv inventory.py inventory.csv
sources.json catalogs.zip header_reader.py proof.py proof.json headers.csv mask_run.py freeze_headers.py""".split()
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
 assert len(meta)==78+1+10+3+2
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
 assert len(inv)==1046 and len({v['key']for v in inv.values()})==1046
 return inv
def build(root):
 inv=inventory(root);guard=keyed(root/'guards.csv');info=keyed(root/'metadata.csv');links=rows(root/'links.csv')
 props=keyed(root/'proposal.csv');assert len(guard)==len(props)==len(links)==39 and len(info)==78
 assert digest(root/'proposal.csv')=='f36cbf02c627e604234d076697e6618e180c90e5673ffd84c47c74a81a273a46'
 g=load(root/'guards.json')['inputs'];assert len(g)==108
 for p,n in [('kepler',5824),('temper',13089)]:
  r=g['PROJECT/astra-exoplanets/habitable-zone/'+p+'/roster.csv.gz']
  assert r['rows']==r['ncoords']==n and r['kind']=='adjacent'
 for k,row in info.items():
  assert {i for i in range(1,18)if(k,i)in inv}=={i+1 for i,u in enumerate(row['quarters'])if u=='1'}
 out=[]
 for t in links:
  k=t['KIC'];j=t['peer'];a=guard[k];assert j==props[k]['peers']
  if t['flags']or int(a['conflict']):continue
  assert float(a['adjacent'])>90 and float(t['minimum'])>90 and float(a['next_kepler'])>125
  assert float(a['peer'])>122 and float(a['other'])>400 and float(a['timing'])>180 and float(a['kepler'])>120
  for z in [k,j]:
   u=info[z];assert not u['flags']and float(u['d34'])<.04 and float(u['kepmag'])>=12
   assert u['pmra']and u['pmdec']and float(u['bright9'])>=180 and float(u['bright12'])>=35
  qs=[q for q in range(1,18)if(k,q)in inv]
  assert len(qs)==int(t['shared'])and all((j,q)in inv for q in qs)
  for q in qs:
   for z,role in [(k,'new_geometry'),(j,'prior_geometry')]:
    out.append(dict(pair=k,role=role,**inv[z,q]))
 assert len(out)==614 and len(set(t['pair']for t in out))==28 and len(set(t['key']for t in out))==len(out)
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
 save(D/'mask_lock.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Kepler 28 pairs and 307 quarters. Only mandatory FITS header ranges of 614 specific objects once verified remotely. No table or image payload permitted. No measurement release.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'mask_lock.sha256').open('x')as f:print(digest(D/'mask_lock.json')+'  mask_lock.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'mask_lock.json')['utc'])
