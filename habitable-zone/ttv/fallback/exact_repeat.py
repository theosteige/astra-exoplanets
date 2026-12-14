"""Independent exact serialized replay. The registered score implementation is read-only."""
from reserve import BASE,evaluate,load,np,json,sha
from test_lock import verify_test
from freeze import digest
def verify():
 assert __debug__
 root=BASE;before=root/'initial'
 old=load(before/'fallback_manifest.json')
 for name,h in old['files'].items():
  src=before/name if(before/name).is_file()else root/name
  assert digest(src)==h,name
 h,_,_=verify_test(root)
 assert old['forecast']==h
 v,arrays=evaluate(root)
 b=(json.dumps(v,indent=1,allow_nan=False)+'\n').encode()
 assert b==(root/'results/scores.json').read_bytes()
 # Document the specific failed original convenience check at the representation boundary.
 oldscore=load(root/'results/scores.json')
 assert oldscore==json.loads(b)
 count=0
 for event in v['exposure']:
  for slot in event['slots']:
   assert isinstance(slot,tuple)
   count+=1
  event['slots']=[list(a)for a in event['slots']]
 assert count==118 and oldscore==v
 with np.load(root/'results/phase.npz',allow_pickle=False)as z:
  assert len(arrays)==len(z.files)==6 and set(arrays)==set(z.files)
  for name,a in arrays.items():
   assert z[name].dtype==a.dtype and z[name].shape==a.shape==(131072,)and z[name].tobytes()==a.tobytes(),name
   assert sha(a.astype('<f8').tobytes())==v['phase_summary'][name]['sha256']
 print('Exact score SHA-256',sha(b),'phase arrays',len(arrays),'slot IDs',count,'retained',v['retained'])
if __name__=='__main__':verify()
