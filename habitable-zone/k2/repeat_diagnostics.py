"""Stress tests for the three exploratory C5+C18 clocks with several consistent dips."""
import csv, math, json, io
from pathlib import Path
import numpy as np
from scipy.special import logsumexp,ndtr,ndtri
from scipy.stats import qmc
from astropy.timeseries import LombScargle
import pdc,continuation_fetch as src
from acquire import sha,write,D
from search import CAD,STEP,prep,templates,phase,raw
from joint import evaluate,diagnostics
from c5_sensitivity import event_windows,stat2
from rescued_compare import seq
from depth_stress import save

STARS={211971189:38.476,211716629:17.839,211900625:43.672}
ROOT=Path('findings/everest2/diagnostics')
def get(e):
 if e not in STARS:raise ValueError(e)
 r=src.roster()[e]
 if r.train!=(5,18) or r.test!=(16,):raise ValueError('assignment changed')
 data=dict(FCOR=list(src.curves(e)),PDC=list(pdc.products(r)),K2SFF=list(raw(r)),SAP=list(pdc.products(r,column='SAP_FLUX')))
 assert all([j[0]for j in a]==[5,18]for a in data.values())
 survey=ROOT.parent/'cross_reductions.csv'
 row=next(v for v in csv.DictReader(survey.open())if int(v['epic'])==e and int(v['sign'])==1 and abs(float(v['p'])-STARS[e])<.001)
 v=dict(first=float(row['first']),period=float(row['p']),duration=float(row['d']),sign=1)
 v['last']=v['first']+math.floor((data['FCOR'][-1][1][-1]+v['duration']-v['first'])/v['period'])*v['period']
 return r,v,data

def margins(w,v):
 # Remove each single cadence by an exact rank-one update of the projected
 # inverse covariance. The fit and clipping of the baseline remain fixed.
 from joint import shape
 a=b=0.;terms=[]
 for l in w:
  h=shape(l.x,v['duration']);K=l.K
  a+=h@K@h;b-=h@l.ky
  i=(h>.08)&(np.diag(K)>0.)
  u=(K@h)[i]/np.sqrt(np.diag(K)[i]);y=l.ky[i]/np.sqrt(np.diag(K)[i])
  terms.append((u*u,u*y))
 if a<=0 or not terms:return {}
 drop=min(np.min((b+y)/np.sqrt(np.maximum(1.e-18,a-x)),initial=np.inf)for x,y in terms)
 # One additional stress removes the most influential point in each event.
 # Windows are mutually disjoint, so these updates add across events.
 loss=[];correction=[]
 for x,y in terms:
  if not len(x):continue
  j=int(np.argmin((b+y)/np.sqrt(np.maximum(1.e-18,a-x))))
  loss.append(x[j]);correction.append(y[j])
 stable=(b+sum(correction))/np.sqrt(max(1.e-18,a-sum(loss)))
 return dict(omit_one=float(drop),omit_one_each=float(stable))
def shift_scores(obs,v):
 e,p,d=v['first'],v['period'],v['duration']
 nphase=int(np.ceil(p/STEP));shifts=np.arange(nphase)/nphase*p
 shifts[shifts>p/2.]-=p
 A=np.zeros(nphase);B=A.copy();N=A.copy()
 for c,t,y,sig in obs:
  x=prep(t,y)
  if x is None:continue
  ref=t[0];size=int(round((t[-1]-ref)/STEP))+1
  q=templates(x,c,ref,size,d)
  if not q:continue
  i,j,z,w,cov,scatter=q
  for k in range(math.floor((t[0]-e)/p),math.ceil((t[-1]-e)/p)+1):
   index=np.rint((e+p*k+shifts-ref)/STEP).astype(int)-i
   valid=(index>=0)&(index<len(w));u=index[valid]
   A[valid]+=w[u]**2;B[valid]+=z[u]*w[u];N[valid]+=w[u]>0
 score=B/np.sqrt(np.maximum(1.e-18,A))
 keep=(abs(shifts)>2*d)&(N>=2)&(A>.25*A[0])
 null=score[keep];med=float(np.median(null));s=float(np.std(null))
 return dict(z=float(score[0]),n=int(N[0]),nphase=len(null)+1,median=med,scatter=s,calibrated=float((score[0]-med)/s),dimming_rank=int(1+np.sum(null>=score[0])),brightening_rank=int(1+np.sum(-null>=score[0])),largest_dimming=float(np.max(null)),largest_brightening=float(-np.min(null)))
def clocks(e,v,data,degree=1,bound=4.,preserve=True,power=15):
 w=event_windows(data,v,degree,bound,preserve=preserve)
 if len(w)<2:return None,None
 d=v['duration'];base=v['first'];nc=round((v['last']-base)/v['period'])
 xlo=np.array([-.65,-.65,np.log(.60),.04]);xhi=np.array([.65,.65,np.log(1.65),.40])
 u=xlo+(xhi-xlo)*qmc.Sobol(4,scramble=True,seed=e).random_base2(power)
 chunks=[evaluate(w,d,1,u[i:i+2048])for i in range(0,len(u),2048)]
 ll,mu,sd=[np.concatenate(a)for a in zip(*chunks)]
 weights=np.exp(ll-logsumexp(ll));rng=np.random.default_rng(e+16)
 n=1024;ix=np.searchsorted(weights.cumsum(),(np.arange(n)+rng.random(n))/n)
 p=u[ix];prob=ndtr(-mu[ix]/sd[ix]);depth=mu[ix]+sd[ix]*ndtri(prob+(1.-prob)*rng.random(n))
 vals=np.c_[base+p[:,0]*d,v['period']+(p[:,1]-p[:,0])*d/nc,d*np.exp(p[:,2]),p[:,3],depth]
 md=np.median(vals,axis=0)
 return vals,dict(n=len(w),ess=1/(weights@weights),epoch=md[0],period=md[1],dur_h=24*md[2],frac=md[3],depth=md[4],depth_std=np.std(vals[:,4]),period_std=np.std(vals[:,1]),epoch_std=np.std(vals[:,0]),duration_std_h=24*np.std(vals[:,2]))
def run():
 checks=[];events=[];phase_table=[];profiles=[];harm=[];rot=[];receipts=[]
 for e in STARS:
  r,v,rawdata=get(e);nc=round((v['last']-v['first'])/v['period'])
  print('Clock',e,v,nc,flush=True)
  for name,items in rawdata.items():
   obs=seq(items);key=dict(epic=e,source=name)
   phase_table.append(dict(**key,**shift_scores(obs,v)))
   for c,t,y,m in items:
    receipts.append(dict(**key,campaign=c,url=m['url'],sha256=m['sha256'],size=m['size']))
    k=abs(phase(t,v['period'],v['first']))>v['duration'];good=k&(abs(y-np.median(y))<8.*max(1.,np.std(y)))
    ls=LombScargle(t[good],y[good]);freq,power=ls.autopower(minimum_frequency=.04,maximum_frequency=8.,samples_per_peak=6)
    i=int(np.argmax(power));rot.append(dict(**key,campaign=c,period=1/freq[i],power=power[i]))
   for order,bound,keep in [(1,4.,True),(1,4.,False),(2,2.85,True),(2,5.,True)]:
    w=event_windows(obs,v,order,bound,preserve=keep)
    q,evt=stat2(w,v)
    if not q:continue
    z=dict(**key,degree=order,bound=bound,preserve=keep)
    checks.append(dict(**z,**q,**margins(w,v)))
    events.extend(dict(**z,**a)for a in evt)
    if name=='SAP' or e!=211716629 or not keep:continue
    vals,fit=clocks(e,v,obs,order,bound,keep)
    if fit:profiles.append(dict(**z,**fit))
   for n in list(range(-4,5))+[.5,-.5]:
    z=dict(v)
    if abs(n)==.5:
     z['first']+=v['period']*.5
     if n<0:continue
    else:z['period']=v['period']*nc/(nc+n)
    w=event_windows(obs,z,preserve=True);q,ev=stat2(w,z)
    if q:harm.append(dict(**key,trial='secondary'if n==.5 else 'primary'if n==0 else 'cycle',period=z['period'],change=n,**q))
   for k in (2,3,4,5):
    z=dict(v,period=v['period']/k);w=event_windows(obs,z,exclude=k,preserve=True);q,ev=stat2(w,z)
    if q:harm.append(dict(**key,trial='divisor',period=z['period'],change=k,**q))
 for name,rows in [('baselines',checks),('events',events),('fixed_phase',phase_table),('ephemerides',profiles),('harmonics',harm),('rotation',rot),('sources',receipts)]:save(ROOT/(name+'.csv'),rows)
 print('Done',len(checks),len(events))
if __name__=='__main__':run()
