"""Derive a transparent result ledger from locked clocks and test outputs."""
from test_lock import *
def report(root=D):
 h,forecast=verify_test(root);test=load(root/'tests/results.json')
 assert test['lock']==h
 totals=Counter();openings=[];signals=[];meta=[]
 for k,(choices,qs)in WHITELIST.items():
  o=test['outcomes'][str(k)]
  assert o['choices']==choices
  for q in qs:
   z=load(root/f'tests/{k}/q{q:02d}.json')
   openings.append(z)
  for obj in forecast[str(k)]:
   j=obj['choice'];label=obj['label'];eligible=obj['eligible'];p,e,d=obj['prediction']['nominal']
   r=o['tests'][str(j)];a=r['primary']
   assert r['sign']==obj['sign'] and r['label']==label and r['grid']==phase_trials(obj)
   success=r['status']in ('dimming for follow-up','brightening passed control gate','positive control: recovered for follow-up')
   if success:assert all(r['tests'].values()) and (eligible or j==0)
   failures=[key for key,result in r.get('tests',{}).items()if not result]
   totals[label]+=1;totals[label+' passed']+=int(success)
   totals[label+' covered']+=int(a['covered'])
   ent=dict(KIC=k,j=j,label=label,period=p,BKJD=e,hours=d*24,quarters=qs,min_n=obj['minimum']['n'],n=a['n'],q=a['quarters'],depth=a.get('depth'),unc=a.get('error'),z=a.get('z'),sap=r['sap'].get('z'),point=r['point'].get('z'),broad=r['broad'].get('z'),linear=r['line'].get('z'),phase=a.get('p_phase'),bright=a.get('p_bright'),covered=a['covered'],draws=a['phase_draws'],adjusted=r.get('corrected_tail'),odd_even=a.get('oddeven'),secondary=a.get('secondary_z'),status=r['status'],failed=failures)
   signals.append(ent)
   print(k,j,label,round(p,5),a['n'],a['quarters'],*[None if ent[m]is None else round(ent[m],3)for m in ('z','sap','point','broad','linear')],r['status'],flush=True)
 received=[q for q in openings if not q.get('unavailable')]
 e=dict(sha256=h,release=test['release'],counts=totals,measurement=dict(attempted=len(openings),received=len(received),untouched=36-len(openings),selected=sum(q['selected'] for q in received),status=Counter(q['status']for q in received),first=min(q['requested']for q in openings),last=max(q['received']for q in received),bytes=sum(q['bytes']for q in received),bytes_skipped=sum(q['full_bytes']-q['bytes']for q in received)),signals=signals)
 return e
if __name__=='__main__':
 z=report();dest=D/'summary.json'
 print(z['measurement'],z['counts'])
 if dest.exists():assert load(dest)==z
 else:save(dest,z)
