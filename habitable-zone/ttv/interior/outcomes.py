"""Summarize the fixed registered tests. Uses only existing ledgers and signed score output."""
from family import *
from test_lock import verify_test
from design import save
def summary():
 h,g=verify_test(D);a=load(D/'tests/results.json');assert a['lock']==h
 res=[];times=[];numbytes=0;valid=0
 for k,items in g.items():
  r=a['outcomes'][k]
  for j,hh in r['source_hashes'].items():
   q=load(D/f'tests/{k}/q{int(j):02d}.json');assert q['sha256']==hh and q['lock']==h
   numbytes+=q['expected_bytes'];times.extend([q['requested'],q['received']]);valid+=q['valid']
  for obj in items:
   index=obj['choice'];mode='control'if not index else ('dimming'if index>0 else 'brightening')
   trial=r['tests'][str(index)];m=trial['primary'];pred=obj['prediction']
   row=dict(KIC=k,choice=index,trial=obj['label'],role=mode,kind=('offset'if pred['resonance'][0]else 'smooth')if pred['resonance'][1]else 'linear',period=pred['nominal'][0],epoch=pred['nominal'][1],hours=24*pred['nominal'][2],estimate_ppm=pred['mean'][3],expected=len(obj['visits']),events=m['n'],quarters=m['quarters'],z=m.get('z'),sap_z=trial['sap'].get('z'),point=trial['point'].get('z'),p_phase=m.get('p_phase'),p_bright=m.get('p_bright'),corrected=trial.get('corrected_tail'),coverage=m['covered'],status=trial['status'],failed=' '.join(s for s,b in trial.get('tests',{}).items()if not b))
   res.append(row)
 frozen=load(D/'forecast/lock.json')
 assert len(times)==2*len(frozen['files'])and numbytes==frozen['bytes']and len(res)==sum(len(v)for v in g.values())
 save(D/'outcomes.csv',res)
 counts={mode:dict(Counter(r['status']for r in res if r['role']==mode))for mode in ['dimming','brightening','control']}
 report=dict(discovery=LOCK,forecast=h,start=min(times),end=max(times),estimated_durations='arrival-time centers and durations frozen on discovery',test_files=len(times)//2,bytes=numbytes,cadences=valid,excluded_assignments=180-len(times)//2,counts=counts,trials=res)
 (D/'outcomes.json').write_text(json.dumps(report,indent=1,allow_nan=False)+'\n')
 print('Test files',report['test_files'],'cadences',valid,'first',min(times),'last',max(times));print(counts)
 for v in res:print(v['role'],v['trial'],round(v['period'],5),v['events'],v['quarters'],round(v['z'],3)if v['z']is not None else 'NA',v['status'])
if __name__=='__main__':summary()
