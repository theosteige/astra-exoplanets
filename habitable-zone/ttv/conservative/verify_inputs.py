"""Check restored training file hashes, array digests, role boundaries, no new exposures."""
from discovery import *
from freeze import save
from design import rows
def audit(root=BASE,write=True):
 r,d=allocation();a=load(BASE/'release.json');v=load(BASE/'allocation.json');seen=set();allrows=[];times=[];catalog=[]
 assert a['sha256']==H and a['confirmed_utc']>v['utc']
 for k,t in r.items():
  receipt=load(root/'derived'/f'{k}.json');prior=ORIGINAL[str(k)]
  f=d[k];assert receipt['KIC']==k and receipt['allocation']==H and receipt['release']==a['remote']
  assert receipt['starts']>a['confirmed_utc']and receipt['ends']>=receipt['starts']and receipt['prior']==prior['sha256']
  assert len(receipt['sources'])==len(f)==len(prior['records'])
  if receipt['mode']=='public':assert len(receipt['retrieved'])==len(f)
  else:assert receipt['mode']=='local'and not receipt['retrieved']
  for i,(z,j,p)in enumerate(zip(receipt['sources'],f,prior['records'])):
   assert z['checksums']>=2 and z['selected']==z['valid']<=z['rows']and z['DATA_REL']==25
   assert all(z[key]==p[key]for key in p)and z['KEPLERID']==k and z['q']==int(j['quarter'])
   assert j['role']=='train'and z['sha256']==j['seen_sha']and int(j['expected'])==z['bytes']and p['utc']<v['utc']
   assert (k,z['q'])not in seen
   if receipt['mode']=='public':
    m=receipt['retrieved'][i]
    assert m['kic']==k and m['q']==z['q']and m['selected']==z['valid']and m['sha256']==z['sha256']and m['etag']==j['etag']
    assert m['requested']>=receipt['starts']and m['received']>=m['requested']and m['received']<=receipt['ends']
    assert m['url'].endswith(j['key'].split('/public/')[-1])
   seen.add((k,z['q']));allrows.append(p)
  values=list(loaded(k,root/'derived'))
  assert len(values)==len(f)
  if prior['partial']:assert receipt['mode']=='public'and not set(prior['prohibited_D'])&{z[0]['q']for z in values}
  elif prior['survey']=='kepler':assert receipt['product']==prior['npz']
  else:
   data=[np.concatenate([q[j] for q in values]).astype(ty)for j,ty in [(1,'<f8'),(3,'<f4'),(2,'<f4')]]
   assert [sha(a.tobytes())for a in data]==prior['extracted']
  times.extend([receipt['starts'],receipt['ends']]);catalog.append(receipt)
 assert len(seen)==len(set(v['sha256']for v in allrows))==load(BASE/'summary.json')['train']['count']
 tests={(int(t['KIC']),int(t['quarter']))for t in rows(BASE/'roles.csv.gz')if t['role']=='test'}
 assert len(tests)==load(BASE/'summary.json')['test']['count'] and seen.isdisjoint(tests)
 raw=gzip.compress(('\n'.join(json.dumps(z,separators=(',',':'))for z in catalog)+'\n').encode(),mtime=0)
 ledger=root/'recovery.jsonl.gz'
 if write and not ledger.exists():atomic(ledger,raw)
 if ledger.exists():assert ledger.read_bytes()==raw
 print('Discovery only',len(seen),'verified original hashes',len(tests),'excluded',sum(z['bytes']for z in allrows),'bytes',sum(z['valid']for z in allrows),'cadences',sum(t['mode']=='local'for t in catalog),'cache stars',min(times),max(times))
if __name__=='__main__':audit()
