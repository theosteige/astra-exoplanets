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
from sources import WAVE,fields,endpoint,params
SEAL="""MASK_PLAN.md SCOPE.md aggregate.py alias_sample.json alignment.py catalog.py catalogs.zip check_catalogs.py community.json cones3.json cross.csv cross.py detector.py eligible.csv estimates.csv excluded.csv.gz feasibility.json field.csv field_guard.csv freeze_headers.py gaia_index.py gaia_pass.log gaia_period.py gaia_static.py gavo.log gavo.py header_reader.py headers.csv identity.csv identity.py inspect_prior.py intervening.csv inventory.log local.json local.log local_check.py mask_run.py mast_tic.py match.log match.py metadata_fetch.py native.py native_sources.json neighbor_shield.csv nss.py object_scope.csv opportunity.py outcomes.csv owners.csv pairs.csv past.py past_apertures.csv past_apertures_full.csv period_links.csv placement.csv placement.log placement.py primary.csv prior_live.log prior_live.py priority.json priority.log priority.py proj.csv projected.csv projected.py proof.json proof.py provenance.json receipt.csv receipt.json.gz sample_field.csv scene.py screen.csv screen.log screen.py shield.csv shield.json shield.log shield.py sources.py static_exclusions.json static_ids.py survey_metadata.py tce.csv tic.csv tic.log vizier.log warning.csv zen.log zen_catalog.py zenodo.json""".split()
DATES=['2009131105131','2009166043257','2009259160929','2009350155506','2010078095331','2010174085026','2010265121752','2010355172524','2011073133259','2011177032512','2011271113734','2012004120508','2012088054726','2012179063303','2012277125453','2013011073258','2013098041711','2013131215648']
def sources(root):
 ref={}
 with zipfile.ZipFile(root/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=7)as z:
  for folder in ['objects','static']:
   for p in sorted((root/folder).glob('*.meta.json')):
    k=str(p.relative_to(root)).removesuffix('.meta.json');v=load(p);b=(root/k).read_bytes()
    assert sha(b)==v['sha256'] and not v['url'].endswith('.fits'),p.name
    z.writestr(k,b);ref[k]=v
  k='static/godoy.csv';b=(root/k).read_bytes()
  z.writestr(k,b);ref[k]=dict(url='https://zenodo.org/records/14774100',sha256=sha(b),bytes=len(b),subset=True)
  for p in sorted((root/'gaia').glob('*.json')):
   k=str(p.relative_to(root));b=p.read_bytes()
   ref[k]=dict(sha256=sha(b),bytes=len(b),catalog=True);z.writestr(k,b)
  for kid in WAVE:
   for p in sorted((root/'prior'/kid).iterdir()):
    if not p.is_file()or p.name in ['target.json','target.html']:continue
    k=str(p.relative_to(root));b=p.read_bytes()
    ref[k]=dict(sha256=sha(b),bytes=len(b),catalog=True);z.writestr(k,b)
 save(root/'provenance.json',ref)
def inventory(root):
 meta=load(root/'provenance.json');cloud={}
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  assert set(z.namelist())==set(meta)
  for k,v in meta.items():
   b=z.read(k);assert sha(b)==v['sha256']and len(b)==v['bytes']
   if not k.startswith('objects/'):continue
   a=Path(k).stem
   assert a not in cloud and v['url']==endpoint and v['params']==params(a)
   r=ET.fromstring(b);assert r.findtext('{*}IsTruncated')=='false'
   prefix=v['params']['prefix'];assert r.findtext('{*}Prefix')==prefix
   cloud[a]={};mid=a.zfill(9)
   for x in r.findall('{*}Contents'):
    key=x.findtext('{*}Key')
    if not key.endswith('_llc.fits'):continue
    assert key.startswith(prefix+'kplr'+mid+'-')
    q=DATES.index(key[-22:-9])
    if not q:continue
    assert q not in cloud[a] and key==prefix+'kplr'+mid+'-'+DATES[q]+'_llc.fits'
    n=x.findtext('{*}Size');tag=x.findtext('{*}ETag').strip('"')
    assert int(n)%2880==0 and int(n)>5*2880 and re.fullmatch('[0-9a-f]{32}(?:-[0-9]+)?',tag)
    cloud[a][q]=dict(KIC=a,q=str(q),key=key,bytes=n,etag=tag,source=v['sha256'])
 return cloud
def gzrows(p):
 with gzip.open(p,'rt')as f:return list(csv.DictReader(f))
def qset(v):return {i+1 for i,j in enumerate(v)if j=='1'}
def qs(v):return set(map(int,v.split()))
def build(root):
 assert len(load(root/'shield.json')['inputs'])==161
 field=fields(root);anc=keyed(root/'pairs.csv');flag=keyed(root/'screen.csv');guard=keyed(root/'shield.csv')
 doors=rows(root/'intervening.csv');creds=inventory(root);out=[]
 assert set(creds)=={r['KIC']for r in field}
 for x in field:
  a=x['KIC'];assert set(creds[a])==qset(x['quarters']),(a,sorted(creds[a]),x['quarters'])
 for k in WAVE:
  u=anc[k];v=flag[k];j=guard[k]
  previous=json.loads(gzip.decompress((root/'receipt.json.gz').read_bytes()))[k]
  other=keyed(root/'outcomes.csv')[k]
  assert not any(k in values for values in load(root/'native_sources.json')['excluded'].values())
  assert set(previous['train'])==qs(v['train'])and set(previous['test'])==qs(v['test'])and not previous['missing']
  assert set(WAVE)==set(keyed(root/'primary.csv'))=={r['KIC']for r in rows(root/'eligible.csv')if r['ranked']=='1'}
  assert other['keep']=='1'and other['D16']=='13'and other['H16']=='4'
  assert not any(r['KIC']in set(keyed(root/'past_apertures_full.csv'))for r in field)
  assert not load(root/'static_exclusions.json')['veto']
  assert not any(v['hits']for v in load(root/'priority.json')['sources'].values())
  assert not any(load(root/'local.json')['hits'][k].values())
  audit=load(root/'community.json')[k]
  assert all(not audit[v] for v in ['json_tag_fields_populated','html_tag_fields_populated','confirmed','files'])
  assert all(int(creds[k][m['QUARTER']]['bytes'])==m['bytes']and m['url'].endswith(creds[k][m['QUARTER']]['key'].split('/public/')[1])for m in previous['records'])
  assert u['train']==v['train'] and u['test']==v['test']and v['ranked']=='1'and not v['preflight']
  assert j['conflict']=='0' and min(float(j[kk])for kk in ('kepler','peer','next_kepler','adjacent'))>125
  assert float(j['timing'])>180 and float(j['other'])>400
  assert not any(r['conflict']=='1' for r in rows(root/'neighbor_shield.csv')if r['host']==k)
  tr,te=qs(u['train']),qs(u['test']);assert tr and te and not tr&te and tr|te==set(creds[k])
  adj={r['peer']:r for r in doors if r['primary']==k and r['sd']=='True'}
  assert adj and set(adj)=={x['KIC']for x in field if x['host']==k and x['KIC']!=k}
  assert not any(r['host']==k and r['KIC'] and float(r['sep_min'])<=125 and r['KIC']!=k and r['KIC']not in adj for r in rows(root/'field.csv'))
  for a,r in adj.items():
   assert qs(r['D'])==tr&set(creds[a])and qs(r['H'])==te&set(creds[a])
  for q in sorted(tr|te):
   eligible=sorted(a for a in adj if q in creds[a])
   if not eligible:continue
   for a in [k]+eligible:
    out.append(dict(pair=k,role='target_geometry'if a==k else'peer_geometry',prior_role='D'if q in tr else'H',**creds[a][q]))
 assert len(out)==len({v['key']for v in out})==68 and sum(x['role']=='peer_geometry'for x in out)==34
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
 if not (D/'catalogs.zip').exists():sources(D)
 if not (D/'proof.json').exists():save(D/'proof.json',prove())
 out=build(D)
 if not (D/'headers.csv').exists():table(D/'headers.csv',out)
 assert rows(D/'headers.csv')==out
 for n in SEAL:assert (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'mask_lock.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Kepler 2 possible survey stars and 2 unassigned aperture owners. Structural ranges for 68 LC headers only on separate remote release. No arrays, measurements, other resources, or changes to roles.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'mask_lock.sha256').open('x')as f:print(digest(D/'mask_lock.json')+'  mask_lock.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'mask_lock.json')['utc'])
