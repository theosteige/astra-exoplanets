"""Repeat historical, digest-pinned TGLC downloads in memory for three D products only."""
from restore import *
if __name__=='__main__':
 t,a=ledger();work=[]
 with requests.Session()as client:
  for g in ['6088101440414573184','1604859408265509632','5260243436088566656']:
   v=reconstruct(g,t,a,client);work.append(v)
   assert sha((D.parent.parent/'ffi/train'/(g+'.npz')).read_bytes())==v['product']
   print(g,len(v['visits']),v['product'],flush=True)
 with (D/'demo.json').open('x')as f:json.dump(work,f,indent=1);f.write('\n')
