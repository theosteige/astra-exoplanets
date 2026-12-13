"""Replay sealed positive-control recovery without changing the original results."""
from heldout import *
CONTROL=Path('findings/controls')
DIGEST='f5b4039694300182c19a4ceefe1901ea9a2f402750e516b98340c4475d56f66d'
def controls(online=False,refit=False):
 f=CONTROL/'seal.json'
 if sha(f.read_bytes())!=DIGEST:raise RuntimeError('control seal changed')
 a=json.loads(f.read_bytes())
 if a['split_sha256']!=LOCK:raise RuntimeError('sample mismatch')
 for name,h in a['inputs'].items():
  if sha(Path(name).read_bytes())!=h:raise RuntimeError('input mismatch '+name)
 zz=json.loads((CONTROL/'predictions.json').read_text())
 old={v['label']:v for v in json.loads((CONTROL/'results.json').read_text())}
 assert len(zz)==len(old)==6
 for row in zz:
  r=sample()[row['epic']];verdict=old[row['label']]
  assert r.control and len(r.test)==1 and r.test[0]==verdict['campaign'] and verdict['seal_sha256']==DIGEST
  rawmeta=verdict['source'];assert rawmeta['time']>a['utc']
  if not online and not refit:continue
  x=np.loadtxt(CONTROL/row['draws'],delimiter=',',skiprows=1)
  if refit:
   for source in row['fit']['files']:
    b,q=retrieve(r.epic,source['camp']);assert q['sha256']==source['sha256']
   samples,info=fit(r,row['discovery'])
   np.testing.assert_allclose(samples,x,rtol=1e-6,atol=1e-8)
  if not online:continue
  def allowed(e,c):return e==r.epic and c==r.test[0]and sha(f.read_bytes())==DIGEST
  b,q=retrieve(r.epic,r.test[0],'test',verifier=allowed)
  if q['sha256']!=rawmeta['sha256']:raise RuntimeError('control light curve changed '+str(r.epic))
  t,y=masked(r,*series(b))
  out=prediction(r.test[0],t,y,x,row['sign'])
  for key in ['predictive','median']:
   for sub in ['corrected','phase_rank','predicted_z','z']:
    np.testing.assert_allclose(out[key][sub],verdict[key][sub],atol=2e-6,rtol=1e-6)
  print(row['label'],round(out['predictive']['corrected'],4),round(out['predictive']['phase_rank'],5),flush=True)
 print('Verified six control forecasts'+(' and original inputs'if refit else '')+(' and held-out results'if online else ''))
if __name__=='__main__':controls('--retrieve'in sys.argv,'--refit'in sys.argv)
