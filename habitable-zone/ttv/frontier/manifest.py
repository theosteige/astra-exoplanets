"""Audit every discovery key and output. Add no observations."""
from discovery import *
def check(derived,out):
 rows,files=allocation()
 n=0;h=hashlib.sha256();records=[];sources=set();count=samples=total=retry=0
 allfiles=set(d.name for d in derived.iterdir()if d.suffix=='.json')
 assert allfiles=={f'{k}.json'for k in rows}
 for k,v in rows.items():
  path=derived/f'{k}.json'
  rec=load(path)
  assert rec['release']=='6a847fef299b9f3b6730e4581b9831d49dc6750e'
  assert rec['allocation']==H and rec['KIC']==k
  records.append(rec)
  seen=[]
  src={int(u['quarter']):u for u in files[k]}
  for z,t,s,p in loaded(k,derived):
   q=z['q'];seen.append(q);key=src[q]['key']
   assert z['kic']==k and z['bytes']==int(src[q]['expected']) and z['DATA_REL']==25
   assert z['url'] in ['https://stpubdata.s3.amazonaws.com/'+key,'https://archive.stsci.edu/missions/kepler/'+key.split('/public/',1)[1]]
   assert z['requested']>'2026-12-14T02:42:07'
   assert z['checksums']>=2 and z['selected']==len(t)==len(s)==len(p)
   assert len(z['sha256'])==64 and z['sha256']not in sources
   sources.add(z['sha256']);n+=1;samples+=len(t);total+=z['bytes'];retry+=len(z['attempts'])
   h.update((z['sha256']+'  '+key+'\n').encode())
  assert sorted(src)==sorted(seen)
  count+=1
 assert count==220 and n==2442 and total==1031328000
 j=('\n'.join(json.dumps(a,separators=(',',':'))for a in records)+'\n').encode()
 dest=out/'receipts.jsonl.gz'
 dest.write_bytes(gzip.compress(j,mtime=0))
 info=dict(allocation=H,hosts=count,source_count=n,expected_bytes=total,samples=samples,source_manifest=h.hexdigest(),uncompressed_sha256=sha(j),receipt_sha256=digest(dest),retries=retry,earliest=min(v['requested']for e in records for v in e['sources']),latest=max(v['received']for e in records for v in e['sources']))
 (out/'receipt_summary.json').write_text(json.dumps(info,indent=1)+'\n')
 print(json.dumps(info,indent=1))
if __name__=='__main__':check(BASE/'derived',BASE)
