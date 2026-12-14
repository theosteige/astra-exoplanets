"""No network access. A new signed allocation is required before correction."""
from freeze import *
import io
from urllib.parse import urlparse,parse_qs
OLD_SHA='f07663b4ed6c584ee172965c5306b8c08e2f384839c4ee34f740f782d366a598'
ORIGINAL='b9db8d0892b95093da0d18450985fd7e8a84e630'
EXTRA='CORRECTION.md verify_correction.py correct.py test_quality.py retrieve.py timing.py reduce_series.py windows.c detect.py controls.py identity.py identity.csv association.py check_mean.py flags.py crosswalk.py layout.py mirror.py aggregate.py recovery.py map_guard.py association/checks.csv association/neighbors.json association/crosswalk.json association/means_1_7.json association/means_8_187.json mirror/verified.json mirror/guards.json mirror/all_guard.csv mirror/all_tail19.json'.split()
def files(b):
 fixed=SEAL+['allocation.json','allocation.sha256']+EXTRA
 for name in ('probes','inc1','inc2','inc3','inc4'):
  fixed.extend([f'mirror/{name}.json',f'mirror/{name}_bits.json'])
 for stem in {v['file']for name in ('probes','inc1','inc2','inc3','inc4')for v in load(b/f'mirror/{name}_bits.json')}:
  assert re.fullmatch(r'bits_[0-9a-f]{14}',stem)
  fixed.extend([f'association/{stem}.json',f'association/{stem}.gz'])
 return sorted(fixed)
def check(b):
 assert __debug__ and verify(b)==OLD_SHA
 first=table(b/'roster.csv');old={r['key']for r in first};cross=load(b/'association/crosswalk.json')
 catalog={a['SOURCE_ID']:a for a in table(b/'association/checks.csv')}
 shifts={v['index']for v in cross if not v['bit_pass']}
 assert len(shifts)==74 and len(catalog)==len(cross)==len(first)==187
 signed=load(b/'mirror/verified.json');success={v['index']:v for v in signed}
 assert len(signed)==len({v['lookup']for v in signed})==74 and set(success)==shifts
 assert len(table(b/'mirror/all_guard.csv'))==113
 assert collections.Counter(v['role']for v in signed)==dict(control=4,science=70)
 receipts={};probes=[];wins=set()
 for name in ('probes','inc1','inc2','inc3','inc4'):
  prop={(u['index'],u['probe']):u for u in load(b/f'mirror/{name}.json')}
  obs=load(b/f'mirror/{name}_bits.json')
  assert len(obs)==len(prop)
  for r in obs:
   label=r['label'];i=r['index'];st=first[i-1];cat=catalog[st['key']]
   assert i in shifts and label not in old and label not in probes and i not in wins
   assert re.fullmatch(r'NGTSJ[0-9]{6}\.[0-9][+-][0-9]{6}',label)
   probes.append(label);plan=prop[(i,label)]
   assert plan['key']==st['key']==r['desired'] and plan['field']==st['field']
   z=r['file'];raw=gzip.decompress((b/f'association/{z}.gz').read_bytes());meta=load(b/f'association/{z}.json')
   assert sha(raw)==meta['sha256']and len(raw)==meta['length']
   url=urlparse(meta['url']);q=parse_qs(url.query)['QUERY'][0]
   assert url.netloc=='archive.eso.org'and url.path=='/tap_cat/sync'
   assert q.startswith('SELECT SOURCE_ID,FLAG,COUNT(1) AS CNT FROM safcat.NGTS_LC_V2 WHERE SOURCE_ID IN (')and q.endswith(') GROUP BY SOURCE_ID,FLAG') and repr(label)in q
   assert all(k not in q for k in ('HJD','SYSFLUX','FLUX_ERR','*'))
   rr=list(csv.DictReader(io.StringIO(raw.decode())));assert set(rr[0])=={'SOURCE_ID','FLAG','cnt'}
   flags=sorted([[int(x['FLAG']),int(float(x['cnt']))]for x in rr if x['SOURCE_ID']==label])
   bits=[sum(n for f,n in flags if f&(1<<k))for k in range(5)]
   target=[int(cat['FLAG_CNT_'+str(v)])for v in range(5)]
   n=sum(n for f,n in flags)
   assert bits==r['bits'] and flags==r['flags'] and n==r['nrows'] and target==plan['required_counts']
   assert r['match']==(bits==target and n==int(st['NPTS_TOTAL']))
   if r['match']:
    u=success[i];assert u['lookup']==label and u['receipt']==z and u['bit_counts']==target and u['flags']==flags and u['expected_count']==n
    assert u['field']==st['field'] and u['key']==st['key']and u['role']==st['role']
    assert u['offset']==plan.get('applied_offset',plan['observed_offset'])and 1<=u['offset']<=plan['omitted']
    wins.add(i)
 assert len(probes)==100 and wins==shifts
 return sum(v['expected_count']for v in signed)
def build(b):
 assert not(b/'correction.json').exists()and not(b/'correction.sha256').exists()and not(b/'corrected').exists()
 total=check(b);inputs={n:digest(b/n)for n in files(b)}
 orig={p.name:digest(p)for p in sorted((b/'layout').glob('*.gz'))}
 a=dict(utc=stamp(),primary=OLD_SHA,primary_remote=ORIGINAL,role='NGTS discovery reassociation only',science=70,control=4,closed='TESS and all other observations',rows=total,sealed=inputs,natural_catalog_order=orig)
 p=b/'correction.json';p.write_text(json.dumps(a,indent=1,allow_nan=False)+'\n')
 (b/'correction.sha256').write_text(digest(p)+'  correction.json\n')
def audit(b=D):
 p=b/'correction.json';a=load(p);h=digest(p)
 assert __debug__ and (b/'correction.sha256').read_text()==h+'  correction.json\n'
 assert set(a['sealed'])==set(files(b))
 for n,v in a['sealed'].items():assert digest(b/n)==v,n
 for n,v in a['natural_catalog_order'].items():
  if (b/'layout'/n).exists():assert digest(b/'layout'/n)==v
 assert a['rows']==check(b) and a['primary']==OLD_SHA and a['primary_remote']==ORIGINAL
 return h
if __name__=='__main__':
 if sys.argv[1:]==['--create']:build(D)
 print(audit(),len(files(D)),check(D))
