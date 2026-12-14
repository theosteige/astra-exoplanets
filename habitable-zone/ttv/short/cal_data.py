"""Truncate previously opened approved discovery controls without accessing any new archive."""
from discovery import *
from design import rows
def old(out=BASE/'cal_data'):
 out.mkdir(exist_ok=True)
 f=BASE.parent/'frontier/derived'
 for row in rows(BASE/'controls.csv'):
  k=row['KIC'];a=f/(k+'.json');b=f/(k+'.npz')
  assert digest(a)==row['receipt'] and digest(b)==row['product']
  m=load(a);assert m['allocation']==row['allocation']
  q=set(map(int,row['quarter_subset'].split()))
  assert q<set(map(int,row['full_train'].split()))
  x=0;ok=[];keep=[]
  for v in m['sources']:
   j=x+int(v['selected'])
   if v['q']in q:ok.extend(range(x,j));keep.append(v)
   x=j
  with np.load(b,allow_pickle=False)as a:
   t,s,p=[a[k][ok]for k in ['t','s','p']]
  rawh=sha(t.tobytes()+s.tobytes()+p.tobytes())
  mem=io.BytesIO();np.savez_compressed(mem,t=t,s=s,p=p)
  o=dict(KIC=int(k),allocation=H,release='previously opened calibration '+row['allocation'],product=sha(mem.getvalue()),array_sha256=rawh,sources=keep)
  path=out/(k+'.npz');receipt=out/(k+'.json')
  if receipt.exists():
   assert load(receipt)['array_sha256']==rawh
  else:
   atomic(path,mem.getvalue());atomic(receipt,(json.dumps(o,indent=1)+'\n').encode())
  print(row['name'],len(keep),len(t),rawh,flush=True)
if __name__=='__main__':old()
