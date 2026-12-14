"""Apply the identical signed predictive translation to observations and controls."""
from heldout import *
from c16_pair import PAIRS,OUT,get_arrays
from verify_controls import DIGEST,CONTROL,controls

def score(c,t,y,x):
 tr=prep(t,y)
 if tr is None:raise ValueError('insufficient usable train')
 tt,resid,sig,rot=tr
 signal=predtest(tt,resid,sig,x,1)
 reverse=predtest(tt,resid,sig,x,-1)
 e,p,d,g,h=np.median(x,axis=0)
 ev=[]
 for j in range(math.ceil((min(t)-e-.5*d)/p),math.floor((max(t)-e+.5*d)/p)+1):
  tc=e+j*p
  # For every resolved event, fit a line to the local continuum, no timing search.
  if np.sum(abs(t-tc)<max(.16,4.*d))<8:continue
  l=win(t,y,sig,tc,d,1,4.)
  if not l:continue
  l.j=j;l.camp=c;q=diagnostics(l,e,p,d,g)
  if q is not None:ev.append(q)
 return dict(campaign=c,dip=signal,rise=reverse,events=ev,median_depth=float(h),sigma=float(sig))

def adjudicate(primary,secondary,cycles):
 def usable(a):
  return [b for b in a['events']if b['cycle']in cycles and b['support']>=.45 and b['n']>=2]
 p,s=map(usable,(primary,secondary))
 if min(len(p),len(s))<2:return 'inconclusive'
 def test(q,z0,fmax):
  u=q['dip']
  if u['corrected']<z0 or u['phase_rank']>fmax or q['rise']['corrected']>=z0:return False
  return u['measured_depth']is not None and .35<=u['measured_depth']/q['median_depth']<=1.80
 def consistency(ev):
  w=np.array([j['err']**-2 for j in ev]);h=np.array([j['depth']for j in ev])
  return w@((h-w@h/w.sum())**2)/(len(w)-1)
 passed=test(primary,4.,.0025)and test(secondary,2.5,.025)
 passed &= sum(a['z']>=1.25 for a in p)>=2 and sum(a['z']>.5 for a in s)>=2
 passed &= min(a['z']for a in p)>-1.5 and consistency(p)<=5.
 return 'recovery'if passed else 'miss'

def control_replay():
 controls(False,False)
 rows=[]
 for trial in json.loads((CONTROL/'predictions.json').read_text()):
  e=trial['epic']
  if e not in (212154564,212072539):continue
  x=np.loadtxt(CONTROL/trial['draws'],delimiter=',',skiprows=1)
  b,q=retrieve(e,16,'test',verifier=lambda e,c:e in (212154564,212072539) and c==16 and sha((CONTROL/'seal.json').read_bytes())==DIGEST)
  old=next(h for h in json.loads((CONTROL/'results.json').read_text())if h['label']==trial['label'])
  assert q['sha256']==old['source']['sha256']
  a=score(16,*series(b),x)
  assert abs(a['dip']['corrected']-old['predictive']['corrected'])<1.e-5
  rows.append(dict(label=trial['label'],epic=e,sha256=q['sha256'],z=a['dip']['corrected'],phase_rank=a['dip']['phase_rank'],opposite_z=a['rise']['corrected']))
 return rows

def synthetic():
 # Check event score polarity and expected scale before recovery. Translate the C5
 # observations into a synthetic local time frame. No new campaign times are read.
 summary=[]
 for e,cycles in PAIRS.items():
  trial,seq=get_arrays(e)
  t,y=seq[0][1:3]
  assert seq[0][0]==5
  x=np.loadtxt(OUT/f'{e}_draws.csv',delimiter=',',skiprows=1)
  t0,p,d,g,h=np.median(x,axis=0)
  mid=t0+np.mean(cycles)*p
  t=t-t[0]+mid-.5*np.ptp(t)
  h_t=h*shape(phase(t,p,t0),d,g)
  for polarity in [0,1,-1]:
   out=score(16,t,y-polarity*h_t,x)
   summary.append(dict(epic=e,injected_sign=polarity,z=out['dip']['corrected'],phase_rank=out['dip']['phase_rank'],reverse_z=out['rise']['corrected'],expected_z=out['dip']['predicted_z']))
  assert summary[-2]['z']>summary[-3]['z']>summary[-1]['z']
 return summary

if __name__=='__main__':
 print('Prior positive controls',control_replay())
 print('Translation tests',synthetic())
