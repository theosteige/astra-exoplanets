"""Freeze a specific discovery-only signal with an independently mirrored brightening."""
from reserve import *
def seal(k):
 folder=BASE/'forecast'/str(k)
 assert not (folder/'lock.json').exists()and not(BASE/'tests'/str(k)).exists()
 a=load(folder/'prediction.json')
 m=load(folder/'mirror.json')
 assert a['KIC']==k==m['KIC']
 assert all(str(v['KIC'])==str(k) and v['key']==str(k) and v['role']=='test'for v in a['test'])
 files='prediction.json events.csv grid.csv.gz mirror.json mirror.csv.gz fixtures.json'.split()
 foot='allocation.json allocation.sha256 receipts.jsonl.gz audit.csv PROTOCOL.md ranges.py discovery.py filtering.py detect.py pairs.c resilient.py evidence.py common.py contrast.py alternatives.py diagnostics.py fixtures.py verify_score.py reserve.py register.py predict.py bright.py stress.py community-all.json ir/catalog.json cross/intervals.json injection_plan.json'.split()
 foot.extend([f'{n}/{k}.json'for n in ['primary','second','cross/profiles']])
 foot.extend([f'prior/{k}/screen.json',f'prior/{k}/gaia.json',f'stress/{k}_{a["choice"]}_primary.json',f'stress/{k}_{a["choice"]}_fields.json',f'stress/{k}_alternatives.json'])
 q=load(BASE/f'prior/{k}/screen.json')
 assert all(q['status'].values())and q['html_ok']and not any(q['nasa'].values())and not q['files']
 t=load(BASE/'community-all.json')[str(k)]
 assert not any(t[s]for s in ['confirmed','files','json_tag_fields_populated','html_tag_fields_populated'])
 intervals=[]
 with gzip.open(BASE/'receipts.jsonl.gz','rt')as f:r=next(x for x in map(json.loads,f)if x['KIC']==k)
 for v in a['test']:
  z=next(x for x in r['headers'][str(k)]if x['quarter']==int(v['quarter']))
  assert z['name']==f"LIGHTCURVE_Q{z['quarter']}" and all(s['hi']<z['data'] or s['lo']>=z['end']for s in r['requests'])
  intervals.append(z)
 inputs={n:digest(BASE/n)for n in sorted(set(SEAL)|set(foot))}
 locked={n:digest(folder/n)for n in files}
 record=dict(KIC=k,allocation=H,utc=stamp(),test=[int(v['quarter'])for v in a['test']],intervals=intervals,inputs=inputs,sealed=locked)
 save(folder/'lock.json',record);h=digest(folder/'lock.json')
 atomic(folder/'lock.sha256',(h+'  lock.json\n').encode())
 assert identity(k)[0]==h
 print('Forecast',k,h,record['test'],len(inputs),len(locked),flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):seal(k)
