"""Make or verify an immutable identity ledger for the K2 discovery photometry."""
import csv,gzip,json,io,sys
from collections import Counter
from acquire import A,D,sha,stamp,sample,write,product,LOCK
from acquire_ext import ext_sample,LOCKS

def folder(stage):return D if stage=='primary'else D/stage

def source_data(stage,check_bytes=False,skip=frozenset()):
 if stage=='primary': stars=sample();root=A/'train';digest=LOCK
 else:stars=ext_sample(stage);root=A/stage;digest=LOCKS[stage]
 dates=[];summary=Counter();rows=[]
 for e,r in stars.items():
  for code in r.train:
   p=root/f'{e}_c{code}.txt.gz';m=p.with_suffix('.json')
   if not p.exists()or not m.exists()or (e,code)in skip:
    rows.append((e,code,'','',''));summary['missing']+=1;continue
   q=json.loads(m.read_text());h=q['sha256']
   assert q['epic']==e and q.get('code',q.get('camp'))==code and q['lock']==digest
   assert q['url'].endswith(product(e,code)) or 'mast.stsci.edu'in q['url']
   dates.append(q.get('utc',q.get('time')))
   excluded=int(q.get('n_excluded',0));raw=q.get('raw_sha256',h)
   if getattr(r,'kind',None)=='blocked':assert excluded>0 and raw!=h
   else:assert excluded==0
   if check_bytes:
    b=gzip.decompress(p.read_bytes());assert h==sha(b)
    if excluded:
     a=q['first']+28;z=q['first']+47
     assert not any(a<=float(line[:line.index(b',')])<z for line in b.splitlines()[1:]if line.strip())
   rows.append((e,code,h,raw if raw!=h else '',excluded))
   summary['available']+=1;summary['bytes_kept']+=p.stat().st_size;summary['points_withheld']+=excluded
 s=io.StringIO();w=csv.writer(s,lineterminator='\n')
 w.writerow(['epic','code','sha256','raw_sha256_if_different','rows_withheld']);w.writerows(rows)
 data=s.getvalue().encode()
 meta=dict(stage=stage,split_sha256=digest,ledger_sha256=sha(data),first_retrieved=min(dates),last_retrieved=max(dates),created=stamp(),summary=dict(summary),
   product='https://archive.stsci.edu/hlsps/'+product(211705744,5),method='Use acquire.product(epic,code) relative to https://archive.stsci.edu/hlsps/. Omitted raw digest means the discovery SHA-256 equals the full product digest. Blank discovery digest means no accepted observation.')
 return data,meta

def omitted(stage):
 p=folder(stage)/'inputs.csv'
 if not p.exists():return set()
 return {(int(q['epic']),int(q['code'])) for q in csv.DictReader(p.open()) if not q['sha256']}

def run(stage,mode):
 d=folder(stage);p=d/'inputs.csv';m=p.with_suffix('.json')
 if mode=='create' and (p.exists()or m.exists()):raise RuntimeError('ledger already exists')
 if mode=='verify' and not (p.exists()and m.exists()):raise RuntimeError('missing ledger')
 data,meta=source_data(stage,check_bytes=mode=='verify',skip=omitted(stage))
 if mode=='create':
  write(p,data);write(m,(json.dumps(meta,indent=2)+'\n').encode())
 elif mode=='verify':
  ref=json.loads(m.read_text());assert p.read_bytes()==data
  for key in ['stage','split_sha256','ledger_sha256']:assert meta[key]==ref[key]
 else:raise ValueError(mode)
 print(stage,mode,meta['ledger_sha256'],meta['summary'],flush=True)
if __name__=='__main__':run(*sys.argv[1:3])
