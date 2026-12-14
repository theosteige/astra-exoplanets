"""Check orbital alternatives after the registered K2 recovery.

All scores are measured on the same K2 exposures. The phase scan describes
the observed noise and activity and does not estimate the global false-positive
probability of the adaptive discovery search.
"""
from clock_211904757 import *
from scipy.special import log_ndtr
from astropy.timeseries import LombScargle
import sys
OUTPUT=ROOT/'eclipse'
def fixed(q,ephem,shift=0.,scale=1.,divide=1):
 e,p,d,g,h=ephem
 p=p/divide;e=e+shift*p;d=d*scale
 v=dict(first=e,period=p,last=e+p*(43*divide),duration=d,sign=1)
 w=event_windows(q,v,degree=1,bound=4.,preserve=False,exclude=(divide if divide>1 else 0))
 ev=depths(w,[e,p,d,g]);a=weighted(ev)
 if len(ev)<2:return None,[]
 return dict(phase=shift,scale=scale,divisor=divide,**a,lo=int(sum(l['z']<0 for l in ev)),
             dep3_hi=max(0.,a['depth'])+3.*a['err'],dep3_lo=a['depth']-3.*a['err']),ev
def timing(w,ephem):
 e,p,d,g,h=ephem
 rows=[]
 for l in w:
  t=e+l.j*p
  # s is a trial shift in days. Integrate over positive amplitude and
  # retain a second likelihood at the common best depth.
  s=np.linspace(-.06,.06,721);mu=l.x+l.c-t
  X=shape(mu[None,:]-s[:,None],d,g)
  a=np.einsum('ij,ij->i',X,X@l.K);b=-(X@l.ky)
  z=b/np.sqrt(a+1.e-8)
  ll=.5*z*z+log_ndtr(z)-.5*np.log(a+1.e-8)
  ll0=b*h-.5*a*h*h
  for tag,logp in [('free',ll),('common',ll0)]:
   prob=np.exp(logp-logsumexp(logp));ix=np.argmax(prob)
   lo,med,hi=np.interp([.16,.5,.84],prob.cumsum(),s)*1440.
   rows.append(dict(camp=l.camp,cycle=l.j,clock_bkjd=t,depth=tag,peak_min=s[ix]*1440.,p16_min=lo,p50_min=med,p84_min=hi,
     boundary_prob=prob[abs(s)>.052].sum(),delta_chi2=2.*(max(logp)-logp[len(s)//2]),best_depth=b[ix]/a[ix]))
 return rows
def rotation(seq_z,ephem):
 e,p,d,g,h=ephem;rows=[]
 for c,t,y,s in seq_z:
  k=abs(phase(t,p,e))>max(.18,d*2.)
  b=t[k];z=y[k];z=np.clip(z-np.median(z),-4.*mad(z),4.*mad(z))
  ls=LombScargle(b,z);f,v=ls.autopower(minimum_frequency=.0125,maximum_frequency=10.,samples_per_peak=16)
  for n,fr in [('peak',f[np.argmax(v)]),('half_frequency',.5/p),('orbital',1./p),('double_frequency',2./p)]:
   A=np.c_[np.ones(len(z)),b-b.mean(),np.sin(2.*np.pi*fr*(b-e)),np.cos(2.*np.pi*fr*(b-e))]
   m=np.linalg.lstsq(A,z,rcond=None)[0]
   rows.append(dict(camp=c,relation=n,period_d=1./fr,fractional_power=ls.power(fr),sin_ppm=m[2],cos_ppm=m[3],amplitude_ppm=np.linalg.norm(m[-2:]),white_ppm=s))
 return rows
def main():
 x=drawtable();mid=np.median(x,axis=0);rows=[];byevent=[];epochs=[];var=[];oddeven=[]
 for key in ['FCOR','K2SFF','PDC']:
  q=seq(merged()[key])
  var.extend(dict(source=key,**r)for r in rotation(q,mid))
  w=views(tag=key);ev=depths(w,mid);a=contrasts(ev)
  for b,c in [('even','odd'),('C5','C16'),('C16','C18'),('C5','C18')]:
   diff=a[b]['depth']-a[c]['depth'];se=np.hypot(a[b]['err'],a[c]['err'])
   oddeven.append(dict(source=key,a=b,b=c,delta_ppm=diff,error_ppm=se,z=diff/se))
  epochs.extend(dict(source=key,**r)for r in timing(w,mid))
  for tag,phase_,width,n in ([('primary',0.,1.,1)]+[('secondary',.5,z,1)for z in [.65,1.,1.5,2.]]+[('alternate',0.,1.,i)for i in range(2,9)]):
   score,v=fixed(q,mid,shift=phase_,scale=width,divide=n)
   if not score:continue
   if tag!='secondary'or width==1.:print(key,tag,n,score['n'],round(score['depth'],1),round(score['err'],1),round(score['z'],2),flush=True)
   rows.append(dict(source=key,kind=tag,**score))
   byevent.extend(dict(source=key,kind=tag,scale=width,divisor=n,**u)for u in v)
 for name,arr in [('tests',rows),('events',byevent),('timing',epochs),('variability',var),('contrasts',oddeven)]:
  save(OUTPUT/(name+'.csv'),arr)
if __name__=='__main__':main()

def allphases():
 # Half-cadence grid. Exclude the primary from the translated templates AND
 # from their baseline. Translated positive and negative statistics use
 # identical input, including the same symmetric rejection of adjacent spikes.
 x=np.median(drawtable(),axis=0);out=[];summ=[]
 for key in ['FCOR','K2SFF','PDC']:
  w=seq(merged()[key]);r=round(x[1]/CAD)
  off=[]
  for j in range(-r,r):
   lag=j/(2.*r)
   if abs(lag*x[1])<.37:continue
   q,v=fixed(w,x,lag)
   if not q or q['n']<5:continue
   t=np.array([u['depth']for u in v]);we=np.array([1./u['err']**2 for u in v]);k=np.argmin(t*np.sqrt(we))
   zr=-(we@t-t[k]*we[k])/np.sqrt(we.sum()-we[k])
   row=dict(source=key,step=j,**q,bright_drop=zr)
   out.append(row);off.append(row)
  primary,_=fixed(w,x)
  for sign in [1,-1]:
   peak=max(off,key=lambda q:sign*q['z'])
   consistent=max([q for q in off if q['chi']<=4.]or off,key=lambda q:sign*q['z'])
   agg=np.array([sign*q['z']for q in off])
   summ.append(dict(source=key,sign=sign,n=len(off),location=np.median(agg),dispersion=mad(agg),primary=primary['z'],
       max_z=sign*peak['z'],phase=peak['phase'],chi=peak['chi'],best_consistent=sign*consistent['z'],consistent_phase=consistent['phase'],consistent_chi=consistent['chi'],rank_against_primary=(1+sum(agg>=primary['z']))/(1+len(off))))
   print(summ[-1],flush=True)
 save(OUTPUT/'phase_scan.csv',out);save(OUTPUT/'phase_summary.csv',summ)
if __name__=='__main__'and '--all-phases'in sys.argv:allphases()
