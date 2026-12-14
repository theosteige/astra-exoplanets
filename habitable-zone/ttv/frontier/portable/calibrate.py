"""Conditioning checks of the forecast rule on discovery data, not new tests."""
from discovery import *
from filtering import mask,residual,LC
from verify_score import score
def train(k,disk=None):
 for m,t,s,p in loaded(k,disk):
  ok=np.ones(len(t),bool)
  for period,ep,d in mask(k):
   ok&=abs(residual(t,period,ep))>.87*d+.5*LC
  yield m,t[ok],s[ok],p[ok]
def run(k,folder=None,disk=None,full=False):
 if (BASE/'forecast'/str(k)/'prediction.json').exists():
  pred=load(BASE/'forecast'/str(k)/'prediction.json')['prediction']
 else:
  with (BASE/'published.csv').open()as f:row=next(v for v in csv.DictReader(f)if int(v['kepid'])==k and v['recover']=='True')
  p,e,d=float(row['koi_period']),float(row['koi_time0bk']),float(row['koi_duration'])/24.
  depth=float(row['koi_depth']);pred=dict(nominal=[p,e,d],sample=[[p,e,d]],mean=[p,e,d,depth],sd=[0.,0.,0.,.35*depth])
 signed=score(pred,train(k,disk),trials=4096 if full else 1536)
 path=(folder or BASE/'calibration');path.mkdir(exist_ok=True)
 (path/f'{k}.json').write_text(json.dumps(signed,indent=1,allow_nan=False)+'\n')
 a=signed['primary'];print(k,signed['status'],a['n'],a['quarters'],a['phase_draws'],round(a.get('z',0),3),round(a.get('phase_mad',0.),3),a.get('p_phase'),round(signed['sap'].get('z',0),3),[t for t,b in signed.get('tests',{}).items()if not b],flush=True)
if __name__=='__main__':
 import sys
 for k in map(int,sys.argv[1:]):run(k)
