"""Evaluate catalog CDPP and raw opportunity ONLY. Not a yield forecast after historic surveys.

No individual visits are read. This calculation is conditional on stellar parameters and
an arbitrary log-period and impact distribution. It cannot establish novelty or reliability.
"""
from design import *
import sys
import numpy as np
from scipy.special import ndtr
from scipy.stats import norm
REPS=16384
PIVOT=(1.5,3.,6.,12.)
CRITICAL=max(3.5,float(norm.isf(.01/(2*25))))
def sample(root,ceiling):
 space=root/'spatial';fields={r['KIC']:r for p in [root/'pairs.csv',space/'pairs.csv']for r in rows(p)}
 limit={r['KIC']:r for p in [root/'eligible.csv',space/'screen.csv']for r in rows(p)}
 controls={r['KIC']:r for r in rows(root/'control_catalog.csv')}
 cal={int(r['q']):(float(r['start']),float(r['end']))for r in rows(root/'calendar.csv')}
 assert len(cal)==17
 spent=read(root/'spent.json')['control']
 this=rows(root/('object_scope.csv'if ceiling else 'roster.csv'))
 science=[];bench=[]
 for line in this:
  k=line['KIC']
  if k in controls:
   a=next(r for r in rows(root/'control_planets.csv')if r['kepler_name']==controls[k]['reference'])
   p,e,width=map(float,[a['koi_period'],a['koi_time0bk'],a['koi_duration']])
   ev={s:[[q,t]for q in spent[k][s]for j in range(-40,60)if cal[q][0]+1.2*width/24.<(t:=e+j*p)<cal[q][1]-1.2*width/24.]for s in ['D','H']}
   # Published model SNR can include signal information from the full mission. These
   # power comparisons are retrospective and cannot be used to train predictions.
   z=float(a['koi_model_snr'])*math.sqrt(len(ev['H'])/(len(ev['H'])+len(ev['D'])))
   bench.append(dict(KIC=k,name=a['kepler_name'],period=p,catalogue_Rp=float(a['koi_prad']),calendar=ev,event_scaling=z))
   continue
  f=fields[k]
  v=limit[k]
  d,h=[items((v if ceiling else line)[key])for key in ('train','test')]
  assert not set(d)&set(h)
  p0,p1=map(float,(v['lo'],v['hi']))
  R,M=float(f['Rad']),float(f['Mass'])
  cdpp=np.array([float(f[z])for z in ['rrmscdpp01p5','rrmscdpp03p0','rrmscdpp06p0','rrmscdpp12p0']])
  assert np.all(np.isfinite(cdpp))and min(cdpp)>0.
  rng=np.random.default_rng(33112241+int(k))
  p=np.exp(rng.uniform(math.log(p0),math.log(p1),size=REPS))
  a=215.032*(M*(p/365.256)**2.)**(1./3.)/R
  b=rng.uniform(0.,1.,size=REPS)
  epoch=130.+rng.random(REPS)*p
  width=24.*p/np.pi*np.arcsin(np.sqrt((1.-b*b)/(a*a-b*b)))
  rms=np.exp(np.interp(np.log(width),np.log(PIVOT),np.log(cdpp)))
  rms*=np.maximum(1.,np.sqrt(1.5/width))
  qlist=d+h;count=np.zeros((len(qlist),REPS),dtype='i2')
  # Complete 1.2 duration margin plus any geometric misses.
  for i,q in enumerate(qlist):
   start,stop=cal[q];margin=1.2*width/24.
   count[i]=np.maximum(0,np.floor((stop-margin-epoch)/p)-np.ceil((start+margin-epoch)/p)+1.)
  for scenario,visible,noise,smear in [('nominal',.86,1.,.84),('stress',.68,1.30,.69)]:
   survived=rng.binomial(count,visible)
   x,y=survived[:len(d)],survived[len(d):]
   nd,nh=x.sum(0),y.sum(0);qd,qh=(x>0).sum(0),(y>0).sum(0)
   usable=(nd>=4)&(qd>=3)&(nh>=2)&(qh>=2)
   strict=usable&(nh>=3)
   for rp in [1.,1.6,2.45]:
    single=1.e6*(rp/(109.076*R))**2/(rms*noise)
    # Geometric approximations absorb one LC exposure, a finite-width transit, and
    # misspecified timing into a mild single-event attenuation.
    single*=.91*np.sqrt(width/np.hypot(width,.49))
    zd=single*np.sqrt(nd);zh=smear*single*np.sqrt(nh)
    soft=usable*ndtr(zd-7.45)*ndtr(zh-CRITICAL)
    hard=strict*ndtr(zd-7.45)*ndtr(zh-norm.isf(.01/(2*(64*19+3))))
    old=ndtr(10.-single*np.sqrt(nd+nh))
    science.append(dict(KIC=k,tier=line['origin']if ceiling else line['source'],Rp=rp,case=scenario,N=REPS,P0=p0,P1=p1,cdpp3=cdpp[1],Dvis=len(d),Hvis=len(h),
      med_D=float(np.median(nd)),med_H=float(np.median(nh)),med_zD=float(np.median(zd)),med_zH=float(np.median(zh)),phase_eligible=float(np.mean(usable)),phase_strict=float(np.mean(strict)),
      transiting_proxy=float(np.mean(soft)),transiting_strict=float(np.mean(hard)),geometric_weight=float(np.mean(soft/a)),geometric_strict=float(np.mean(hard/a)),
      prior_threshold_stress=float(np.mean(old*soft/a))))
 return science,bench
def run(root,ceiling):
 tag='upper'if ceiling else 'assigned'
 science,bench=sample(root,ceiling)
 save(root/('opportunity_'+tag+'.csv'),science)
 groups=[]
 for scenario in ['nominal','stress']:
  for rp in [1.,1.6,2.45]:
   v=[m for m in science if m['case']==scenario and m['Rp']==rp]
   groups.append(dict(case=scenario,Rp=rp,hosts=len(v),median_paired=float(np.median([m['phase_eligible']for m in v])),
    mean_if_transiting=float(np.mean([m['transiting_proxy']for m in v])),
    sum_if_one_each=sum(m['geometric_weight']for m in v),strict_if_one_each=sum(m['geometric_strict']for m in v),
    below10_stress=sum(m['prior_threshold_stress']for m in v)))
 result=dict(role='calendar-only',panel=tag,assumptions='One circular equator-to-limb non-grazing transiter profile, log-uniform P over catalog HZ intersection. CDPP, 0.86/0.68 visibility and timing-loss proxy. No system multiplicity, prior detections, intrinsic occurrence, contamination, full gate, or projection uncertainty modeled. The synthetic old SNR<10 stress weights low total SNR and is not calibrated.',reps=REPS,threshold=CRITICAL,benchmarks=bench,summary=groups)
 with (root/('opportunity_'+tag+'.json')).open('x')as g:print(json.dumps(result,indent=1,allow_nan=False),file=g)
 print('summary',[(r['case'],r['Rp'],round(r['mean_if_transiting'],3),round(r['sum_if_one_each'],4))for r in groups])
 print('retrospective',[(r['name'],len(r['calendar']['D']),len(r['calendar']['H']),round(r['event_scaling'],2))for r in bench])
if __name__=='__main__':
 assert sys.argv[1:]in (['upper'],['assigned'])
 run(D,sys.argv[1]=='upper')
