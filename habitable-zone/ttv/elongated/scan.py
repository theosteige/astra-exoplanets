"""One deterministic signed search on the authorized train set and prior controls."""
from detect import *
import gzip,os
from design import rows
from discovery import utc
def audit(root=BASE):
 a,f=allocation();result=[];times=[];raw=[]
 for k,r in a.items():
  q=load(root/f'derived/{k}.json')
  assert q['allocation']==H and q['release']==load(BASE/'release.json')['remote']and q['KIC']==k
  assert q['product']==digest(root/f'derived/{k}.npz')
  assert {o['q']for o in q['sources']}==set(map(int,r['train'].split()))
  assert len(q['sources'])==len(f[k])and len(list(loaded(k,root/'derived')))==len(f[k])
  for z,key in zip(q['sources'],f[k]):
   assert z['q']==int(key['quarter'])and z['bytes']==int(key['expected'])and z['requested']>load(BASE/'release.json')['confirmed_utc']
   assert z['etag']==key['etag']
   assert z['url'].endswith(key['key'].split('/public/')[-1])
   raw.append(z['sha256']);times.extend([z['requested'],z['received']])
  result.append(q)
 assert len(set(raw))==len(raw)==sum(len(v)for v in f.values())
 b=gzip.compress(('\n'.join(json.dumps(j,separators=(',',':'))for j in result)+'\n').encode(),mtime=0)
 a=root/'receipts.jsonl.gz'
 if a.exists():assert a.read_bytes()==b
 else:atomic(a,b)
 print('Receipts OK',len(result),len(raw),min(times),max(times),digest(a),sum(s['selected']for v in result for s in v['sources']),flush=True)
def search(v,out,root=BASE,control=False,rich=True):
 k=int(v['KIC']);path=out/(v['tag']+'.json'if control else f'{k}.json');disk=root/'derived'
 if path.exists():return
 before=time.time()
 z=detect(v,disk,rich=rich,unmask=v['name']if control else False)
 z.update(allocation=H,arrays=load(disk/f'{k}.json')['array_sha256'],control=control,rich=rich)
 if control:
  p,e,d=map(float,[v['P'],v['E'],v['hours']]);d/=24.;z.update(name=v['name'],tag=v['tag'])
  for tag in ['dip','bright']:
   matches=[i+1 for i,u in enumerate(z[tag])if abs(u['P']/p-1.)*z['span']<d and abs(residual(u['E'],p,e))<d]
   z['rank_'+tag]=min(matches,default=None)
 out.mkdir(exist_ok=True)
 atomic(path,(json.dumps(z,indent=1,allow_nan=False)+'\n').encode())
 def top(a):
  if not a:return None
  return (round(float(a[0]['P']),6),round(float(a[0]['z']),2),round(float(a[0]['loo']),2),a[0]['n'])
 print(v['index'],k,round(time.time()-before,3),top(z['dip']),top(z['bright']),z.get('rank_dip'),z.get('rank_bright'),flush=True)
def run(cmd,root,idx0=1,idx1=1000):
 a,_=allocation()
 if cmd=='audit':audit(root)
 elif cmd=='controls':
  b=rows(BASE/'controls.csv')
  for i,w in enumerate(b):
   k=int(w['kepid']);p=float(w['koi_period'])
   v=dict(a[k],index=-i,P=p,E=w['koi_time0bk'],hours=w['koi_duration'],name=w['kepler_name'],tag=w['kepoi_name'],pmin=max(1.5,.58*p),pmax=2.0*p)
   search(v,root/'cal_scan',root,True,rich=True)
 elif cmd=='science':
  for k,v in a.items():
   if int(v['science'])and idx0<=int(v['index'])<=idx1:search(v,root/'scan',root,False,True)
 else:raise ValueError(cmd)
if __name__=='__main__':run(sys.argv[1],Path(os.environ.get('ELONGATED_ROOT',str(BASE))),*map(int,sys.argv[2:]))
