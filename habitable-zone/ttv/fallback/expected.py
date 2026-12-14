"""Illustrative sensitivity and geometric expectations on catalog-only inputs."""
from census import *
from scipy.special import ndtr
calendar={int(v['q']):(float(v['start'])+.5,float(v['end'])-.5)for v in read(T/'remnant/calendar.csv')}
def simulate(v,N=4096):
 rng=np.random.default_rng(736215+int(v['KIC']))
 qd=[int(x)for x in v['train'].split()];qh=[int(x)for x in v['test'].split()]
 assert set(qd).isdisjoint(qh)and len(qd)>=10 and len(qh)>=3
 window=np.array([calendar[q]for q in qd+qh]);span=np.diff(window,axis=1).sum()
 live=np.clip(float(v['dutycycle'])*float(v['dataspan'])/span,.20,.965)*.92
 R,M,lo,hi=[float(v[n])for n in ['Rad','Mass','prv','pem']]
 ecc=np.minimum(.40,abs(.1*rng.normal(size=N)));es=ecc*np.sin(2*np.pi*rng.random(N))
 P=lo*(hi/lo)**rng.random(N)
 ok=P>lo*(1.-ecc**2)**(-3./8.)
 phase=rng.random((N,1,1));events=np.diff(np.floor(window[None,:,:]/P[:,None,None]+phase),axis=2)[:,:,0]
 observed=rng.binomial(np.maximum(0,events.astype(int)),live)
 nd=observed[:,:len(qd)].sum(1);nh=observed[:,len(qd):].sum(1)
 usable=ok&(nd>=5)&(nh>=3)&((observed[:,len(qd):]>0).sum(1)>=2)
 # Depth factor and finite-cadence losses. No true spot, masking or completeness correction.
 mu=rng.uniform(.0,.9,size=N)
 T14=1.816*R*(P/M)**(1./3.)*np.sqrt(1.-mu**2)*np.sqrt(1.-ecc**2)/(1.+es)
 noise=np.exp(np.interp(np.log(T14),np.log([1.5,3.,6.,12.]),np.log([float(v['rrmscdpp'+s])for s in ['01p5','03p0','06p0','12p0']])))
 se=(.82+.15*np.sqrt(1.-mu**2))*np.sqrt(np.clip(T14/(T14+.49),.1,1.))*1.e6*(1./(109.076*R))**2/noise
 geo=.90*.00465047*R/(M*(P/365.256)**2)**(1./3.)*(1.+es)/(1.-ecc**2)
 # Parent sparse seed threshold varies by trial count, near 2.6-3.0. Both independent
 # visibility and Gaussian errors are crude. No inference on pipeline completeness.
 out=[]
 for rad,w in [(.7,.04),(1.,.06),(1.3,.05),(1.6,.05),(2.3,.06)]:
  single=se*rad**2
  z=single*np.sqrt(nd);zz=single*np.sqrt(nh);total=single*np.sqrt(nd+nh)
  def select(s):return 1.-(1.-s)**nd-nd*s*(1.-s)**np.maximum(0,nd-1)
  for name,new,old in [('linear',.76,.85),('jitter',.65,.36),('large_shift',.60,.23)]:
   # Diagnostic envelope, conditional on timing pattern. No assumption that
   # all systems are shifted, or that pipeline and reanalysis are independent.
   score=ndtr(z*new-7.5)*ndtr(zz*new-5.)*usable
   pairs=select(ndtr(single*old-2.8))
   def num(f):return float(np.mean(geo*score*f))*w
   out.append(dict(KIC=v['KIC'],name=name,rad=rad,mass=w,score=float(score.mean()),live=live,gross=num(1.),three_plus=float(usable.mean()),median_D=float(np.median(nd)),median_H=float(np.median(nh)),medianP=float(np.median(P)),median_zD=float(np.median(z*new)),median_zH=float(np.median(zz*new)),median_raw_z=float(np.median(total)),insufficient_seeds=num(1.-pairs),below10=num(total*old<10.),both=num((1.-pairs)*(total*old<10.)),band=num((total*old>=7.)&(total*old<10.)),zone23=num(zz*new>=7.)))
 return out
if __name__=='__main__':
 subjects=read(D/'metadata.csv.gz')
 results=[r for v in subjects for r in simulate(v)]
 for key in ['linear','jitter','large_shift']:
  x=[r for r in results if r['name']==key]
  out=['gross','insufficient_seeds','below10','both','band','zone23']
  print(key,'all',*[round(sum(r[z]for r in x),5)for z in out])
  for rad in sorted(set(r['rad']for r in x)):
   a=[r for r in x if r['rad']==rad]
   print(rad,*[round(sum(r[z]for r in a),5)for z in out])
 save('forecasts.csv.gz',results)
