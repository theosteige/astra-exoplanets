"""Portable selection. No network calls and no editing of scientific outputs."""
from test_lock import *
def create(stage=False):
 h,plan,old=verify_test(D)
 items=set(selected(D))|{'forecast/lock.json','forecast/lock.sha256','reproduce.py','public_replay.py','package.py'}
 for k in read(D/'roster.csv'):items.add('derived/'+k['KIC']+'.npz')
 if not stage:
  items.update(['unlock.json','REPORT.md','results/phase.npz','results/scores.json','replay_instructions.md','tests/started.json','tests/spent_before.json'])
  for v in plan['science_files']:
   for suffix in ('npz','json'):items.add("tests/science/%s/q%02d.%s"%(v['KIC'],int(v['quarter']),suffix))
  for k,x in old['control'].items():
   for q in x['H']:
    for suffix in ('npz','json'):items.add('tests/controls/%s/%d.%s'%(k,q,suffix))
  if (D/'tests/failed.jsonl').is_file():items.add('tests/failed.jsonl')
 m={n:digest(D/n)for n in sorted(items)}
 assert all(b'/'+b'Users/' not in (D/n).read_bytes() for n in items)
 return dict(allocation=LOCK,remote=REMOTE,forecast=h,scored=not stage,files=m)
if __name__=='__main__':
 assert sys.argv[1:]==['seal']
 m=create(False);save(D/'fallback_manifest.json',m)
 print('Digest',digest(D/'fallback_manifest.json'),len(m['files']))
