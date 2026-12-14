"""Standalone allocation verifier. Structural metadata and prior D digests only."""
from pathlib import Path
from collections import Counter
import sys,csv,json,gzip,io,itertools,hashlib,datetime,re,zipfile
import xml.etree.ElementTree as ET
D=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
digest=lambda p:sha(Path(p).read_bytes())
load=lambda p:json.loads(Path(p).read_text())
def save(p,v):
 with p.open('x')as f:print(json.dumps(v,indent=1,allow_nan=False),file=f)
def read(p):
 with (gzip.open(p,'rt')if p.name.endswith('.gz')else p.open())as f:return list(csv.DictReader(f))
SEAL="""PLAN.md adjacent.csv aggregate.py aliases.json alignment.py
all_kois.csv all_ps.csv anchor_density.csv arch_match.csv assignment.py
benchmark.log benchmark.py calendar.csv catalogs.zip catalogue.py
checkpoint.py clockmask.py community.json cones3.json control_origin.json
controls.csv cross.csv cross.py design.py discovery.py
eb_matches.json efficiency.py engine.py evidence.py exclusion.json
exclusion.py feasibility.py field.csv field_guard.csv filtering.py
freeze.py gaia_catalogs.json gaia_index.py gaia_period.py gaia_static.py
gavo.py history.json identities.csv identity.csv identity.py
injection_plan.json injection_summary.py inspect_prior.py inventory.csv inventory.py
known_periods.py known_prf.csv kois.csv leakage.csv ledger.json.gz
legacy_prf.csv local.json map_null.py masks.csv mast_tic.py
match.py menu.csv menu.py metadata_fetch.py near_archive.json
neighbor_shield.csv nss.py objects.py old_scalar.py opportunities.csv.gz
other_clock.csv pairs.csv parent_receipts.py pilot.csv pixel_inventory.csv
pixels.py placement.csv placement.py power.csv preliminary_aliases.json
prior_live.py prior_review.json prior_sources.json proj.csv proposal.csv
propose.py ps.csv public_periods.json receipt.csv receipt.json.gz
reference.py relation.py requirements.txt retry_fop.py roles.csv.gz
roster.csv sampling.py scalar.py scan.py scene.py
schedule.py scrutiny.py shield.csv shield.json shield.py
shortlist.py smoke.log smoke.py sources.json stellar.py
stellar_checks.csv summary.csv summary.json survey_metadata.py tce.csv
tic.csv train.c warning.csv""".split()
SCI=set('6036286 8282651 9411412 9114614 9458266'.split())
CTRL=set('9205938 5609593 11669125 11177676'.split())
def collect():
 files={};refs={};s=D.parent.parent
 for n in ['ttv/interior/all_host_metadata.csv.gz','ttv/interior/static/furlan2.tsv','ttv/eclipse/current.csv','ttv/opal/calendar.csv','ttv/ridge/inherited.json','ttv/ridge/guard_extra.json','ttv/resonance/portable/resonance_manifest.json','refs/kepler/ks.csv.gz','refs/kepler/koi.csv.gz','refs/kepler/ps.csv.gz','refs/kepler/tce.csv.gz']:
  refs[n]=digest(s/n)
 for stem,v in load(D/'exclusion.json')['prior'].items():
  folder='ttv/'+stem+'/';key=folder+'allocation.json'
  refs[key]=digest(s/key);assert refs[key]==v['allocation']
  seal=load(s/key)['sealed']
  for name,h in v['proof'].items():assert seal[name]==h==digest(s/folder/name)
 for n,h in load(D/'history.json')['sources'].items():
  assert digest(s/'astra-exoplanets/habitable-zone'/n)==h
 assert digest(D/'calendar.csv')==refs['ttv/opal/calendar.csv']
 with zipfile.ZipFile(D/'catalogs.zip','x',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as z:
  for folder in ['objects','static']:
   for p in sorted((D/folder).glob('*.meta.json')):
    key=str(p.relative_to(D)).removesuffix('.meta.json')
    meta=load(p);b=(D/key).read_bytes()
    assert sha(b)==meta['sha256']and '.fits'not in meta['url'] and len(b)==meta['bytes']
    z.writestr(key,b);files[key]=meta
 save(D/'sources.json',dict(external=refs,catalogs=files))
 save(D/'gaia_catalogs.json',{p.name:load(p)for p in sorted((D/'gaia').glob('*.json'))})
 prior={}
 for k in sorted(SCI):
  root=D/'prior'/k;report=load(root/'screen.json');receipt={}
  for p in sorted(root.glob('*.meta.json')):
   key=p.name.removesuffix('.meta.json');r=load(p);b=(root/key).read_bytes()
   assert digest(root/key)==r['sha256'] and r['n']==len(b)
   receipt[key]=r
  x=load(root/'target.json')
  assert str(x['basic_info']['tic_id'])==report['TIC']
  assert all(report['status'].values()) and not x['ctois'] and not x['tois']
  assert set(report['status'])==set(receipt)
  prior[k]=dict(receipts=receipt,parsed=report,errors=(root/'errors.log').read_text()if(root/'errors.log').exists()else'')
 save(D/'prior_sources.json',prior)
def validate(root):
 def rows(n):return read(root/n)
 def obj(n):return load(root/n)
 def keyed(n):return {v['KIC']:v for v in rows(n)}
 m=obj('sources.json')['catalogs'];assert len(m)==37
 cloud={};unc=[];older=[]
 with zipfile.ZipFile(root/'catalogs.zip')as z:
  assert set(z.namelist())==set(m)
  for k,r in m.items():
   b=z.read(k);assert sha(b)==r['sha256']and len(b)==r['bytes']
   if r['url']=='https://mast.stsci.edu/api/v0/invoke':
    j=json.loads(r['params']['request']);assert j['service']=='Mast.Catalogs.Filtered.Tic'and j['params']['filters'][0]['paramName']=='ID'
    assert json.loads(b)['status']=='COMPLETE'
   elif k.startswith('objects/'):
    assert r['url']=='https://stpubdata.s3.amazonaws.com/'and r['params']['list-type']=='2'
    f=ET.fromstring(b);assert f.findtext('{*}IsTruncated')=='false' and f.findtext('{*}Prefix')==r['params']['prefix']
    for y in f.findall('{*}Contents'):cloud[y.findtext('{*}Key')]=(int(y.findtext('{*}Size')),y.findtext('{*}ETag').strip('"'),r['sha256'])
   elif k.startswith('static/known_'):
    assert r['url']=='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
    base='select kepid,kepoi_name,koi_model_snr,koi_dicco_mra_err,koi_dicco_mdec_err,koi_dicco_msky_err from '
    query=r['params']['query'];assert query.startswith(base)
    table=query[len(base):].split()[0];assert table in {'q1_q17_dr25_koi','q1_q17_dr25_sup_koi','cumulative','q1_q17_dr24_koi','q1_q16_koi'}
    assert query.startswith(base+table+' where kepoi_name in (')
    for v in csv.DictReader(io.StringIO(b.decode())):
     if table=='q1_q17_dr25_koi':unc.append(v)
     else:older.append(dict(v,table=table))
   else:
    assert k.startswith('static/')and r['url'].startswith(('https://dc.g-vo.org/tap/sync','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv','https://exoplanetarchive.ipac.caltech.edu/TAP/sync','https://archive.stsci.edu/missions/kepler/ffi_footprints/','https://kona.ubishops.ca/architecture/'))
 assert len(unc)==19 and unc==rows('known_prf.csv')
 order=lambda r:(r['kepoi_name'],r['table'])
 assert sorted(older,key=order)==sorted(rows('legacy_prf.csv'),key=order) and len(older)==12
 inv={(v['KIC'],int(v['q'])):v for v in rows('inventory.csv')}
 tp={(v['KIC'],int(v['q'])):v for v in rows('pixel_inventory.csv')}
 assert set(inv)==set(tp)and len(inv)==194
 for v in itertools.chain(inv.values(),tp.values()):assert cloud[v['key']]==(int(v['bytes']),v['etag'],v['source'])
 a=keyed('roster.csv');science={k for k,v in a.items()if v['science']=='1'}
 data=keyed('identity.csv');sh=obj('shield.json');sh2=keyed('shield.csv')
 assert len(data)==12 and set(data)==set(keyed('proposal.csv'))==set(keyed('pairs.csv'))==set(sh2)
 assert len(a)==9 and set(a)==SCI|CTRL and science==SCI==set(keyed('pilot.csv'))==set(keyed('identities.csv'))
 assert len(sh['inputs'])==146 and sh['thresholds']==dict(kepler=125.,timing=180.,tess=315.,other=400.,adjacent=125.)
 assert sh['inputs']['PROJECT/k2/tmp/twovisit/member.csv']['sha256']=='bfd2e018cdc51285e75742790e31be997e0e5979b415f02061c343a72e27481d'
 ex=obj('exclusion.json')
 assert set(ex['absent_from_prior_roles'])==set(data)and len(ex['prior'])==6 and len(ex['specific_metadata_rows'])==9
 for k,v in ex['prior'].items():
  assert v['allocation']==obj('sources.json')['external']['ttv/'+k+'/allocation.json']and set(v['KICs']).isdisjoint(data)
 for v in ex['specific_metadata_rows']:
  z=v['program'];src='PROJECT/ttv/'+z+'/'+v['table']
  assert v['KIC']in data and data[v['KIC']]['GaiaDR3']==v['GaiaDR3'] and data[v['KIC']]['TIC']==v['TIC']
  assert ex['prior'][z]['proof'][v['table']]==sh['inputs'][src]['sha256']
 assert all(v['agrees']==v['tm_ok']=='1'and v['GaiaDR3']==v['source_id']for v in data.values())
 guards=rows('shield.csv')+rows('neighbor_shield.csv');assert len(guards)==len(rows('field_guard.csv'))==263
 assert len(rows('field.csv'))==315 and len(rows('opportunities.csv.gz'))==270
 assert not any(x['conflict']=='1'for x in rows('shield.csv'))
 assert {v['host']for v in guards if v['conflict']=='1'}==set('10917043 5364071 6020753 8216763 9458266 9787239 9941066'.split())
 edge='2127360527924202624'
 for v in guards:
  if v['host']not in SCI:continue
  assert min(float(v[y])for y in ['kepler','peer'])>125. and float(v['timing'])>180. and float(v['other'])>400.
  if v['gaia']==edge:assert v['host']=='9458266'and v['KIC']=='-1'and float(v['adjacent'])>120.7 and v['conflict']=='1'
  else:assert float(v['adjacent'])>125. and v['conflict']=='0'
 z=[r for r in rows('adjacent.csv')if r['KIC']in SCI];assert len(z)==1
 e=z[0];assert (e['gaia'],e['peer'],e['DcrossH'],e['HcrossD'])==(edge,'9458375','11','6')
 assert set(e['peerD'].split())-{'6'}==set(a['9458266']['train'].split())
 assert set(e['peerH'].split())-{'11'}==set(a['9458266']['test'].split())
 assert all(float(r['margin'])>12 and not r['aligned']for r in rows('warning.csv')if r['KIC']in SCI)
 assert not any(v['bleed_risk']=='1'for v in rows('proj.csv')if v['KIC']in SCI)
 audit=obj('prior_review.json');src=obj('prior_sources.json');comm=obj('community.json')
 assert set(audit)==set(src)==set(comm)==set(obj('aliases.json'))==SCI
 assert sum(len(v['file_metadata'])for v in audit.values())==42
 for k,v in src.items():
  assert len(v['receipts'])==7 and v['parsed']['TIC']==a[k]['TIC']and v['parsed']['nasa']==audit[k]['NASA']
  assert v['receipts']['target.json']['sha256']==comm[k]['target.json']['sha256']
  assert v['receipts']['target.html']['sha256']==comm[k]['target.html']['sha256']
  assert not audit[k]['TOI']and not audit[k]['CTOI']and not audit[k]['NASA']['toi']
  assert len(audit[k]['file_metadata'])==comm[k]['files']and v['parsed']['html_ok']
  assert len(comm[k]['html_grid_lengths'])==10
  assert all(any(abs(float(r['per'])/float(t['period'])-1.)<.001 for t in rows('masks.csv')if t['kepid']==k)for r in audit[k]['models'])
 near=obj('near_archive.json');jobs=obj('gaia_catalogs.json');assert len(near['positions'])==138
 assert set(near['primary'].values())==SCI and len(near['identified'])==7 and len(rows('other_clock.csv'))==8
 for tag,names in near['coverage'].items():
  assert tag in ('frequency','period','known_system','transit_period')
  for f in names:
   h=jobs[f];assert h['targets']==near['positions']
   assert not any(str(z['source_id'])in near['primary']for z in h['exact'])
   assert set(h['requested_fields'])<=set('source_id known_system gaia_candidate_id gaia_confirmed_id origin solution_type transit_period frequency period'.split())
   assert all(m['status']==206 and len(m['sha256'])==64 for m in h['requested'])
 assert set(obj('public_periods.json'))==SCI
 origin=obj('control_origin.json');assert set(origin['products'])==CTRL and len(origin['roles'])==48
 assert origin['manifest']==obj('sources.json')['external']['ttv/resonance/portable/resonance_manifest.json']
 assert origin['allocation']=='e8dfede481d3e9b8030575dbd4af21e41bc3732c7b90cb8f89f49e2fe167da99'
 history=obj('history.json');blocked=set(history['blocked'])
 assert len(blocked)>=262 and set(data).isdisjoint(blocked)
 assert set(itertools.chain.from_iterable([*history['prospective'].values(),*history['exclude_dirs'].values()]))==blocked
 ledger=json.loads(gzip.decompress((root/'ledger.json.gz').read_bytes()));assert set(ledger)==set(a)
 external=json.loads(gzip.decompress((root/'receipt.json.gz').read_bytes()));assert set(external)==set(data)
 roles=rows('roles.csv.gz');assert len(roles)==131==len({(v['KIC'],v['quarter'])for v in roles})
 assert [q for q in roles if q['KIC']not in science]==origin['roles']
 rolekey={(r['KIC'],int(r['quarter'])):r for r in roles}
 for k,r in a.items():
  m=ledger[k];qset=lambda key:set(map(int,r[key].split()))
  assert m['survey']==r['survey']
  if k in science:
   orig=external[k]
   assert orig['train']==list(map(int,data[k]['train'].split()))and orig['test']==list(map(int,data[k]['test'].split()))
   if k=='9458266':
    assert m==dict(orig,records=[v for v in orig['records']if v['QUARTER']!=11],train=[v for v in orig['train']if v!=11],test=[v for v in orig['test']if v!=6],npz=None,bytes=None,restricted=True)
    assert (k,6)not in rolekey and (k,11)not in rolekey
   else:assert m==orig
   assert qset('test')==set(m['test'])and len(qset('test'))==(3 if k=='9458266'else 4)
   assert m['src']in history['sources']and all(str(z['KEPLERID'])==k for z in m['records'])
  else:assert r['test']==''and r['control'].startswith('Kepler-')
  assert not set(m['train'])&set(m['test'])
  assert qset('train')==set(m['train'])-set(m['missing'])=={x['QUARTER']for x in m['records']}
  assert qset('missing')==set(m['missing'])==set()
  assert 1.<float(r['pmin'])<float(r['pmax'])
  for q in qset('train')|qset('test'):
   v=rolekey[k,q]
   if k in science:
    f=inv[k,q]
    assert v['key']==f['key']and v['expected']==f['bytes']and v['etag']==f['etag']and v['tpf_key']==tp[k,q]['key']
   if q in qset('train'):
    original=next(t for t in m['records']if t['QUARTER']==q)
    assert original['bytes']==int(v['expected'])and v['role']=='train'and v['seen_sha']==original['sha256']and len(v['seen_sha'])==64
   else:assert v['role']=='test'and v['seen_sha']==''
 for tag,num,b in [('train',112,47903040),('test',19,9095040)]:
  v=[r for r in roles if r['role']==tag];assert len(v)==num and sum(int(t['expected'])for t in v)==b
 masks=rows('masks.csv');assert len(masks)==12 and all(z['kepid']in a and float(z['halfwidth_days'])>0 for z in masks)
 assert sum(m['kepid']in science and m['source']=='ARCH'for m in masks)==7
 assert all(z['mode']=='hard'for z in masks)
 for r in rows('controls.csv'):
  assert r['koi_disposition']=='CONFIRMED'and a[r['kepid']]['control']==r['kepler_name']
  assert sum(x['label']==r['kepler_name']and x['kepid']==r['kepid']for x in masks)==1
 y=obj('injection_plan.json');assert y['signs']==[1,-1]
 assert len(y['plans'])==15 and {r['KIC']for r in y['plans']}==science
 assert len(set((x['KIC'],x['Rp'])for x in y['plans']))==15
 for x in y['plans']:
  r=a[str(x['KIC'])];assert int(r['science'])==1 and float(r['pmin'])<=x['P']<=float(r['pmax'])
  assert x['training']>=4 and x['verification']>=2 and x['k']==x['j']==0
 assert Counter(x['Rp']for x in y['plans'])=={1.30:5,1.6:5,2.3:5}
def verify(root=D):
 assert __debug__
 q=load(root/'allocation.json');assert set(q['sealed'])==set(SEAL)
 for n,h in q['sealed'].items():assert digest(root/n)==h,n
 h=digest(root/'allocation.json');assert (root/'allocation.sha256').read_text()==h+'  allocation.json\n'
 validate(root);return h
def seal():
 assert not any((D/n).exists()for n in ['allocation.json','allocation.sha256','release.json','derived','tests'])
 if not (D/'catalogs.zip').exists():collect()
 assert len(set(SEAL))==len(SEAL)
 validate(D)
 for n in SEAL:assert (D/n).is_file()and (b'/'+b'Users/')not in (D/n).read_bytes(),n
 save(D/'allocation.json',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),scope='Replay only the 64 exact original Kepler D hashes for 5 targets plus 48 prior control D hashes for 4 control hosts after explicit release. All 19 T, omitted Q6 and Q11 on 9458266, pixels and all other measurements remain sealed.',sealed={n:digest(D/n)for n in SEAL}))
 with (D/'allocation.sha256').open('x')as f:print(digest(D/'allocation.json')+'  allocation.json',file=f)
if __name__=='__main__':
 if sys.argv[1:]==['seal']:seal()
 print('Verified',verify(),len(SEAL),load(D/'allocation.json')['utc'])
