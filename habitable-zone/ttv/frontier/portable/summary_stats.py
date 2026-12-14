"""Derive the tabular post-run summary strictly from frozen forecasts and scores."""
from pathlib import Path
import argparse,math,json,csv,io
BASE=Path(__file__).resolve().parent
load=lambda p:json.loads(p.read_text())
def rows():
 stars={int(z['KIC']):z for z in csv.DictReader((BASE/'roster.csv').open())}
 for d in sorted((BASE/'tests').iterdir(),key=lambda d:load(d/'started.json')['utc']):
  k=int(d.name);a=stars[k];q=load(BASE/'forecast'/d.name/'prediction.json')
  pred=q['prediction'];info=load(d/'result.json');v=info['result'];p=v['primary']
  assert p['covered']
  cal=load(BASE/'calibration'/(d.name+'.json'))['primary']
  period,epoch,duration=pred['nominal']
  yield dict(KIC=k,TIC=a['TIC'],utc=load(d/'started.json')['utc'],release=info['release'],lock=info['lock'],
    P_days=period,epoch_BKJD=epoch,duration_hours=duration*24,projected_mean_depth_ppm=pred['mean'][3],
    projected_sd_ppm=pred['sd'][3],discovery_z=cal['z'],requested_quarters=' '.join(v['quarter']for v in q['test']),
    contributing_quarters=p['quarters'],events=p['n'],positive=p['positive'],phase_trials=p['phase_draws'],
    depth_ppm=p['depth'],error_ppm=p['error'],z=p['z'],sap_z=v['sap']['z'],fixed_z=v['point']['z'],broad_z=v['broad']['z'],
    phase_tail=p['p_phase'],bright_tail=p['p_bright'],phase_mad=p['phase_mad'],phase_median=p['phase_median'],
    secondary_n=p['secondary_n'],secondary_z=p['secondary_z'],oddeven=p['oddeven'],
    worst_event_omission_z=min(w['z']for w in p['remove_event']),worst_quarter_omission_z=min(w['z']for w in p['remove_quarter']),
    failed=' '.join(n for n,b in v['tests'].items()if not b),decision=v['status'])
def outputs():
 a=list(rows());t=io.StringIO();w=csv.DictWriter(t,fieldnames=list(a[0]),lineterminator='\n');w.writeheader();w.writerows(a)
 # Illustrative common depth multiplier only. Individual test decisions and thresholds remain unchanged.
 x=[r['projected_mean_depth_ppm']/r['error_ppm']for r in a];y=[r['z']for r in a]
 info=sum(v*v for v in x)
 q=dict(interpretation='Descriptive post hoc pool only. Conditional on independent Gaussian measurement errors and fixed forecast depths. No occurrence or validation inference.',
    traces=len(a),events=sum(v['events']for v in a),phase_mad_range=[min(r['phase_mad']for r in a),max(r['phase_mad']for r in a)],
    max_abs_z=max(map(abs,y)),nominal_at_or_above_four=sum(v>=4 for v in x),predicted_z=x,
    depth_multiplier=sum(m*z for m,z in zip(x,y))/info,standard_error=1/math.sqrt(info))
 return {'outcomes.csv':t.getvalue(),'aggregate.json':json.dumps(q,indent=1,allow_nan=False)+'\n'}
def verify():
 for name,text in outputs().items():assert (BASE/name).read_bytes()==text.encode(),name
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');args=p.parse_args()
 if args.write:
  for name,text in outputs().items():
   with (BASE/name).open('x')as f:f.write(text)
 verify();print(outputs()['aggregate.json'])
