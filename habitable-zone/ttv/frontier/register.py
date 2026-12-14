"""Seal one specific Kepler forecast. This program never opens a reserve."""
from reserve import identity,BASE,atomic,utc,save,digest,H,load
import sys
def seal(k):
 folder=BASE/'forecast'/str(k)
 assert not(folder/'lock.json').exists()and not(BASE/'tests'/str(k)).exists()
 p=load(folder/'prediction.json')
 files=['prediction.json','events.csv','grid.csv.gz','fixtures.json']
 names='PROTOCOL.md PLAN.md allocation.json allocation.sha256 receipts.jsonl.gz receipt_summary.json filtering.py discovery.py freeze.py detect.py pairs.c resilient.py evidence.py fixtures.py verify_score.py reserve.py register.py predict.py calibrate.py stress.py controls.json controls_second.json'.split()
 names.extend([f'{f}/{k}.json'for f in ['scan','second','calibration']])
 names+=[f'prior/{k}/screen.json',f'prior/{k}/gaia.json',f"stress/{k}_{p['choice']}_scan.json"]
 q=load(BASE/f'prior/{k}/screen.json');assert all(q['status'].values())
 for name in ('arxiv','datacite','zenodo'):assert q[name]['n']==0
 assert not any(q['nasa'].values())and q['counts']['files']==0 and q['html_ok']
 v=load(BASE/f'prior/{k}/gaia.json');assert all(v[t]==[]for t in ('vari_eclipsing_binary','vari_planetary_transit','gaia_exoplanet_candidates'))
 for m in sorted((BASE/'prior'/str(k)).glob('*.meta.json')):
  source=m.with_suffix('').with_suffix('')
  assert digest(source)==load(m)['sha256']
  names.append(str(m.relative_to(BASE)))
 controls=load(folder/'fixtures.json')['results'];assert controls['1']['status']=='recovered for follow-up'and controls['-1']['status']=='not recovered'
 qtest=[int(row['quarter'])for row in p['test']]
 save(folder/'lock.json',dict(KIC=k,utc=utc(),allocation=H,discovery_commit='6a847fef299b9f3b6730e4581b9831d49dc6750e',receipt_commit='f7128d63623e48af295305b70331fdfa07a3ade4',scope='One disjoint test after independent remote verification and explicit release',test=qtest,inputs={t:digest(BASE/t)for t in names},sealed={t:digest(folder/t)for t in files}))
 h=digest(folder/'lock.json');atomic(folder/'lock.sha256',(h+'  lock.json\n').encode())
 assert identity(k)[0]==h
 print(k,h,len(names),len(files),qtest)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):seal(k)
