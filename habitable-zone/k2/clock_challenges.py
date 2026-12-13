"""Conditional ephemeris, stellar rotation, secondary eclipse and reduction stresses.
The K2 clock is fixed at the medians of the combined discovery trapezoid fit.
"""
from ephemeris_k2 import *
from c17_score import filter_series
from scipy.signal import find_peaks
def seq(t,z,se,tc,d,g):
 # se in ppm, z carries signed residuals in units of se.
 j=np.searchsorted(t,tc);A=B=H=0.
 for u in range(-3,3):
  k=np.clip(j+u,0,len(t)-1)
  h=shape(t[k]-tc,d,g)*((j+u>=0)&(j+u<len(t)))
  m=h/se[k];A=A+m*m;B=B-z[k]*m;H=H+h*CAD/d
 return A,B,H
def grid_scores(data,ep,shift):
 e,p,d,g,h=ep
 B=A=H=0.;n=[];ev=[]
 for c,(t,z,se) in data.items():
  j=np.arange(math.floor((t.min()-e)/p)-1,math.ceil((t.max()-e)/p)+2)
  origin=e+j*p
  off=shift[c] if isinstance(shift,dict)else shift
  T=origin[None,:]+np.asarray(off)[:,None]
  a,b,h=seq(t,z,se,T,d,g)
  A=A+a.sum(1);B=B+b.sum(1);H=H+h.sum(1)
  n.append((h>.30).sum(1));ev.append(b/np.sqrt(np.maximum(a,1.e-25)))
 Z=B/np.sqrt(np.maximum(A,1.e-24))
 return dict(z=Z,depth=B/np.maximum(A,1.e-24),err=1./np.sqrt(np.maximum(A,1.e-24)),covered=sum(n),
    peak=np.hstack(ev).max(1),trough=np.hstack(ev).min(1))
def at(result,i):
 return {k:v[i]for k,v in result.items()}
def scan():
 ep=np.median(drawtable(),axis=0)
 e,p,d,g,h=ep
 series={};rotation={};rotationrows=[];summary=[];secondary=[];shifted=[];phaseout=[]
 for c in CYCLES:
  t,y,_=lc(c)
  series[c]=filter_series(t,y)
  rot=rotperiod(t,y,ep);rotation[c]=rot
  for j in CYCLES[c]:
   origin=e+p*j
   rotationrows.append(dict(camp=c,cycle=j,tc=origin,period=rot,porb_prot=p/rot,
      twice_p_minus_81rot_hours=24.*(2*p-81*rot),fraction_since_campaign=((origin-t[0])/rot)%1.))
 for camp in [0,6,17]:
  data={c:v for c,v in series.items()if not camp or c==camp}
  offsets=p*np.arange(-1098,1099)/2196.
  res=grid_scores(data,ep,offsets)
  valid=(abs(offsets)>.14)&(res['covered']>={0:6,6:3,17:3}[camp])
  phaseout.extend(dict(camp=camp,shift=of,**at(res,i))for i,of in enumerate(offsets))
  core=at(res,len(offsets)//2);x=res['z'][valid]
  now=dict(camp=camp,ndisplacements=len(x),raw=core['z'],depth=core['depth'],err=core['err'],
    covered=core['covered'],center=np.median(x),scale=mad(x),max_shift=x.max(),min_shift=x.min(),
    phase_rank=(1.+sum(x>=core['z']))/(1+len(x)),scale_corrected=(core['z']-np.median(x))/max(1.,mad(x)))
  idx=np.argmax(np.where(valid,res['z'],-1.e9));now['highest_shift_d']=offsets[idx]
  summary.append(now)
  print('camp',camp,'blind',np.round([now[k]for k in ['raw','depth','err','scale_corrected','max_shift','min_shift','phase_rank']],4),flush=True)
  for q in range(2,9):
   shifts=p*np.arange(1,q)/q
   result=grid_scores(data,ep,shifts)
   for i,delta in enumerate(shifts):
    r=at(result,i)
    secondary.append(dict(camp=camp,denominator=q,numerator=i+1,shift_d=delta,**r))
    if q==2:print('secondary',camp,'coverage',r['covered'],'z,depth,err',np.round([r['z'],r['depth'],r['err']],3),flush=True)
  xx=np.arange(-76,77)*.5
  results=grid_scores(data,ep,{c:xx*rotation[c]for c in CYCLES})
  for i,k in enumerate(xx):shifted.append(dict(camp=camp,rotations=k,**at(results,i)))
  k=(xx!=0.)&(results['covered']>={0:6,6:3,17:3}[camp]);z=results['z'][k]
  print('rotation',camp,'max/min',np.round([z.max(),z.min()],3),flush=True)
 save(BASE/'rotations.csv',rotationrows);save(BASE/'phase_statistics.csv',summary)
 save(BASE/'secondary.csv',secondary);save(BASE/'rotation_offsets.csv',shifted)
 # The densely correlated phase grid is a diagnostic rather than independent trials.
 f=BASE/'phase_grid.csv.gz';s=io.StringIO()
 w=csv.DictWriter(s,list(phaseout[0]),lineterminator='\n');w.writeheader();w.writerows(phaseout)
 if not f.exists():write(f,gzip.compress(s.getvalue().encode(),mtime=0))
def reductions():
 params=np.median(drawtable(),axis=0);rows=[];obs=[];clocks=[]
 settings=[('PDC_base',{}),('PDC_mask_zero',dict(mask=-1)),('PDC_local_only',dict(h=0,cut=None)),
  ('PDC_no_flare_clip',dict(cut=None)),('PDC_linear',dict(degree=1)),('PDC_constant',dict(degree=0)),
  ('PDC_short',dict(radius=2.)),('PDC_long',dict(radius=6.)),('PDC_lowharm',dict(h=2)),('PDC_highharm',dict(h=8)),
  ('PDC_narrow',dict(bound=2.85)),('PDC_extended',dict(bound=6.)),('SFF',dict(kind='K2SFF')),('EVEREST_K2phot',dict(kind='ALT'))]
 for mode,options in settings:
  w=views(**options);events=depths(w,params)
  obs.extend(dict(model=mode,**a)for a in events)
  v=contrasts(events)
  odd=v['odd'];even=v['even'];sig=(odd['depth']-even['depth'])/np.hypot(odd['err'],even['err'])
  rows.extend(dict(model=mode,sample=key,odd_minus_even_z=sig,**val)for key,val in v.items())
  print(mode,v['all']['n'],np.round([v['all']['z'],v['all']['depth'],v['all']['drop'],sig],2),flush=True)
  if mode in ['PDC_mask_zero','PDC_no_flare_clip','PDC_linear','PDC_long','SFF','EVEREST_K2phot']:
   y,ess=integrate(w,nlog=14,draws=2048)
   clocks.extend(summarize(y,ess,mode))
 save(BASE/'reduction_stress.csv',rows);save(BASE/'reduction_events.csv',obs);save(BASE/'alternate_clocks.csv',clocks)
if __name__=='__main__':scan();reductions()
