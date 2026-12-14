"""Verify native discovery IDs, role boundaries, exact digests and owner exclusions. No measurements."""
from identity import *
import re
def harvest():
 limit()
 pairs=read(D/'pairs.csv');links=read(D/'intervening.csv')
 selected={u['KIC']:u for u in pairs};peers={u['peer']for u in links}
 assert len(selected)==35 and len(peers)==102
 hashes={};groups={}
 def add(path):
  buf=path.read_bytes();hashes[str(path.relative_to(P))]=digest(buf);return buf
 roster={}
 for stem in ['kepler','temper']:
  for path in sorted((A/stem).rglob('prospective.json')):
   groups[str(path.relative_to(P))]=sorted({str(x['KIC'])for x in json.loads(add(path))['targets']})
  groups[stem+'_reserved']=sorted(q.name for q in (P/(stem+'_reserved')).iterdir() if q.is_dir()and q.name.isdigit())
  for r in csv.DictReader(io.StringIO(gzip.decompress(add(A/stem/'roster.csv.gz')).decode())):
   k=r['KIC']
   if k in peers:raise ValueError('assigned neighbor')
   if k in selected:
    assert stem=='kepler'and k not in roster and r['control']=='False'and r['nknown']=='0'
    assert all(r[c]==selected[k][c]for c in r)
    roster[k]=r
 blocked=set().union(*map(set,groups.values()))
 assert not blocked.intersection(set(selected)|peers)and roster.keys()==selected.keys()
 prior=load(D.parent/'fallback/history.json')
 assert not set(prior['blocked']).intersection(set(selected)|peers)
 base=A/'kepler/training_receipts.jsonl.gz';rows=[];stored={};seen=set();allquarter=set()
 payload=gzip.decompress(add(base))
 for line in payload.splitlines():
  v=json.loads(line);m=v['m'];k=str(m['kic'])
  if k not in selected:continue
  assert k not in stored
  x=selected[k];p=nums(x['train']);u=nums(x['test']);assert set(m['train'])==p and not (p&u)
  avail={r['QUARTER']for r in m['records']}
  assert avail|set(m['missing'])==p and not avail.intersection(m['missing']) and len(m['records'])==len(avail)
  for t in m['records']:
   q=t['QUARTER'];assert t['KEPLERID']==int(k)and t['DATA_REL']==25 and t['checksums']==3 and t['valid']>0
   assert t['sha256']not in seen and re.fullmatch('[a-f0-9]{64}',t['sha256']) and t['bytes']%2880==0
   assert t['url'].endswith('_llc.fits')and ('kplr'+k.zfill(9)+'-')in t['url']
   assert (k,q)not in allquarter and q not in u
   seen.add(t['sha256']);allquarter.add((k,q))
  stored[k]=dict(records=m['records'],train=m['train'],test=sorted(u),missing=m['missing'],npz=v['h'],bytes=v['n'],survey='kepler',sha256=digest(line),src=str(base.relative_to(A)))
  rows.append(dict(KIC=k,rank=int(x['rank']),D=len(avail),H=len(u),absent=packed(m['missing']),bytes=sum(r['bytes']for r in m['records']),npy_bytes=v['n'],cache_exists=int((P/'kepler_cache'/(k+'.npz')).is_file()),min_crowd=min(r['CROWDSAP']for r in m['records']),min_flfrc=min(r['FLFRCSAP']for r in m['records']),original_record=digest(line),npz=v['h']))
 assert stored.keys()==selected.keys()
 summary=dict(sha256=hashes,excluded=groups,previous_train=len(seen),host_count=len(stored),test=sum(len(z['test'])for z in stored.values()),raw_bytes=sum(u['bytes']for u in rows),cached=sum(u['cache_exists']for u in rows),npz_bytes=sum(u['npy_bytes']for u in rows),missing=sum(len(z['missing'])for z in stored.values()))
 save(D/'native_sources.json',summary)
 write(D/'receipt.csv',sorted(rows,key=lambda z:z['rank']))
 with (D/'receipt.json.gz').open('xb')as f:f.write(gzip.compress(json.dumps(stored,separators=(',',':')).encode(),mtime=0))
 print({k:v for k,v in summary.items()if k not in ('sha256','excluded')})
 print('sparse or crowded',[(r['KIC'],round(r['min_crowd'],3),r['absent'])for r in rows if r['min_crowd']<.78 or r['absent']])
if __name__=='__main__':harvest()
