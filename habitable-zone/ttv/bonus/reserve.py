"""Read-only verification by default. Acquire only explicitly signed KBonus BKG forecast intervals."""
from discovery import *
from verify_score import score
from contrast import rivals,decision
from freeze import SEAL
def save(p,obj):atomic(p,(json.dumps(obj,indent=1,allow_nan=False)+'\n').encode())
def identity(k):
 assert __debug__ and verify()==H
 origin=BASE/'forecast'/str(k)
 path=origin/'lock.json';h=digest(path);lock=load(path)
 assert (origin/'lock.sha256').read_text()==h+'  lock.json\n'
 assert lock['allocation']==H and lock['KIC']==k
 for n,v in lock['inputs'].items():assert digest(BASE/n)==v,n
 for n,v in lock['sealed'].items():assert digest(origin/n)==v,n
 a=load(origin/'prediction.json');b=load(origin/'mirror.json')
 assert a['KIC']==b['KIC']==k and a['allocation']==b['allocation']==H
 with gzip.open(BASE/'roles.csv.gz','rt')as f:rows=[x for x in csv.DictReader(f)if int(x['KIC'])==k]
 test=[x for x in rows if x['role']=='test']
 train=[x for x in rows if x['role']=='train']
 assert test==a['test']and all(t['key']==str(k)for t in test)
 assert [int(t['quarter'])for t in test]==lock['test']
 assert set(a['training_sources'])=={v['quarter']for v in train}
 assert not set(a['training_sources'])&set(str(v)for v in lock['test'])
 with gzip.open(BASE/'receipts.jsonl.gz','rt')as f:r=next(x for x in map(json.loads,f)if x['KIC']==k)
 assert a['training_digest']==r['array_sha256']
 assert a['training_sources']=={str(v['q']):v['sha256']for v in r['sources']}
 idx={t['quarter']:t for t in r['headers'][str(k)]if t['quarter'] in lock['test']}
 assert len(idx)==len(test) and idx=={t['quarter']:t for t in lock['intervals']}
 for q,d in idx.items():
  assert d['name']==f'LIGHTCURVE_Q{q}' and d['header']<d['data']<d['end']
  assert all(s['hi']<d['data'] or s['lo']>=d['end']for s in r['requests'])
 return h,a,b,idx
def recover(src,geometry,base,release,lock):
 q=int(src['quarter']);assert src['role']=='test'and geometry['quarter']==q
 path=base/f'Q{q:02d}.json';product=path.with_suffix('.npz')
 if path.exists():
  old=load(path);assert old['lock']==lock and old['release']==release and old['src']==src
  if not old.get('unavailable'):assert digest(product)==old['product']
  return
 assert not product.exists();log=[]
 rec=dict(src=src,lock=lock,release=release,begin=stamp(),requests=log)
 try:
  h,raw,lo,end=header(src,geometry['header'],log)
  assert sha(raw)==geometry['header_sha256'] and lo==geometry['data'] and end==geometry['end']
  assert explicit(h,src,False)==q
  rawbody=getbytes(src,lo,end-1,log,'Quarter',q)
  info,data=lc(src,False,raw,rawbody)
  assert info['q']==q and info['kic']==int(src['KIC'])
  a=io.BytesIO();np.savez_compressed(a,**data);buf=a.getvalue()
  rec.update(info=info,product=sha(buf),array_sha256=sha(b''.join(data[n].tobytes()for n in sorted(data))))
  atomic(product,buf)
 except Exception as exc:
  rec.update(unavailable=True,error=repr(exc)[:180])
 rec['end']=stamp();save(path,rec)
def quantify(k,base):
 h,a,b,index=identity(k);start=load(base/'started.json');assert h==start['lock'] and k==start['KIC']
 curves=[];missing=[];receipts={}
 for src in a['test']:
  q=int(src['quarter']);path=base/f'Q{q:02d}.json';r=load(path);receipts[q]=digest(path)
  assert r['src']==src and r['lock']==h and r['release']==start['release']
  if r.get('unavailable'):missing.append(q);continue
  ix=index[q];payload=[x for x in r['requests']if x['kind']=='Quarter']
  assert len(payload)==1 and payload[0]['q']==q and payload[0]['lo']==ix['data'] and payload[0]['hi']+1==ix['end']
  assert all(x['status']==206 and (x['kind']=='Quarter'or ix['header']<=x['lo']<x['hi']<ix['data'])for x in r['requests'])
  assert payload[0]['sha256']==r['info']['sha256']
  dest=path.with_suffix('.npz');assert digest(dest)==r['product']
  with np.load(dest,allow_pickle=False)as f:v={n:f[n]for n in f.files}
  assert sha(b''.join(v[n].tobytes()for n in sorted(v)))==r['array_sha256']
  mask=np.isfinite(v['s'])
  curves.append((r['info'],v['t'][mask],v['s'][mask].astype(float),v['p'][mask].astype(float)))
 def reflected():
  for z,t,s,p in curves:
   if len(t):yield z,t,2.*np.median(s)-s,2.*np.median(p)-p
 pos=score(a['prediction'],curves);neg=score(b['prediction'],reflected())
 other=rivals(k,a['prediction'],curves)
 state='incomplete' if missing else decision(pos,neg,other)
 return dict(KIC=k,lock=h,release=start['release'],status=state,missing=missing,receipts=receipts,dip=pos,mirror=neg,rivals=other)
def run(k,approved=None,release=None):
 h,a,b,idx=identity(k);base=BASE/'tests'/str(k)
 if approved or release:
  assert approved==h and re.fullmatch('[a-f0-9]{40}',release) and release!=RELEASE
  base.mkdir(parents=True,exist_ok=True)
  start=base/'started.json'
  if not start.exists():save(start,dict(KIC=k,lock=h,release=release,begin=stamp()))
  else:assert load(start)['release']==release and load(start)['lock']==h
  if not (base/'result.json').exists():
   for src in a['test']:recover(src,idx[int(src['quarter'])],base,release,h)
   save(base/'result.json',quantify(k,base))
 if (base/'result.json').exists():
  v=quantify(k,base);assert json.loads(json.dumps(v))==load(base/'result.json')
  print(k,v['status'],[(tag,round(v[tag]['primary'].get('z',0.),3),v[tag]['primary']['n'])for tag in ['dip','mirror']],flush=True)
 else:print(k,'sealed, no data requested',h)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('k',type=int);p.add_argument('--approved');p.add_argument('--release');v=p.parse_args();run(v.k,v.approved,v.release)
