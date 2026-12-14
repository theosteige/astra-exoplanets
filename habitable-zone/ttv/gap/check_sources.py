"""Optional online byte-identity check of spent prefix files only. Never searches or scores."""
from reproduce import integrity
from test_lock import verify_test,audit,WHITELIST
from freeze import D,load,sha,digest
import argparse,numpy as np
def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--download-spent',choices=['train','tests','all'],required=True)
 args=parser.parse_args()
 integrity()
 from discovery import source as get_train,loaded
 from reserve import source as get_test
 receipt,train,_=audit();h,family=verify_test()
 count=total=0
 def compare(key,raw,values):
  for a,b in zip(raw,values):
   assert np.array_equal(a,b),key
 if args.download_spent in ('train','all'):
  for k in receipt:
   for q,t,s,p in loaded(k):
    r=train[k,q['q']]
    m,raw=get_train(r,expected_sha=q['sha256'])
    assert m['sha256']==q['sha256']and m['selected']==q['selected']
    compare((k,q['q']),raw,(t,s,p))
    count+=1;total+=m['bytes']
   print('Training checked',k,count,total,flush=True)
 if args.download_spent in ('tests','all'):
  for k in WHITELIST:
   permit=family[str(k)][0]['test']
   for r in permit:
    q=int(r['quarter']);doc=load(D/f'tests/{k}/q{q:02d}.json')
    if doc.get('unavailable'):continue
    m,raw=get_test(r,permit,expected_sha=doc['sha256'])
    assert m['sha256']==doc['sha256']and m['selected']==doc['selected']
    with np.load(D/f'tests/{k}/q{q:02d}.npz',allow_pickle=False)as b:
     compare((k,q),raw,tuple(b[v]for v in ['t','s','p']))
    count+=1;total+=m['bytes']
   print('Verification checked',k,count,total,flush=True)
 print('Public archive comparison passed',count,'prefixes,',total,'bytes')
if __name__=='__main__':main()
