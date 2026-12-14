"""Replay both signs and selection on synthetic calendars built entirely from D."""
from replication import *
from discovery import loaded
import collections,sys
from phase_uncertainty import centers
def analog(root,rep,mode,ideal=False,strip=None):
 seed=240117+rep
 rng=np.random.default_rng(seed);p,draw=model_input(root)
 samples={};history={}
 for k in sorted({x['KIC'] for x in p['clocks']}):
  trial=[s for s in p['clocks']if s['KIC']==k];r=trial[0]
  posterior={s['id']:int(rng.integers(2048)) for s in trial}
  original=list(loaded(k,root/'derived'));eligible=[u for u in original if np.ptp(u[1])>65.]or original
  inputs=[]
  for q in map(int,r['prior'].split()):
   a,b=CAL[q];z,t,s,f=eligible[int(rng.integers(len(eligible)))]
   assert q!=z['q'] and z['q']not in set(map(int,r['prior'].split()))
   history[k,q]=z['q']
   if ideal:
    t=np.arange(a,b,LC);f=1.e6+rng.normal(size=len(t))*25.;s=f.copy()
   else:
    # Retain common D cadence gaps, approximate duration and variability. Shifted source
    # blocks can contain old signals. Omit each seam and never warp the timestamps.
    span=max(np.ptp(t)+LC,b-a)
    delta=rng.random()*span;dtime=np.mod(t-t[0]+delta,span)
    j=np.argsort(dtime);j=j[(dtime[j]<b-a)&(abs(dtime[j]-delta)>.5)]
    t=a+dtime[j];s=s[j];f=f[j]
   model=np.zeros(len(t))
   for j,u in enumerate(trial):
    if strip is not None and j!=strip%len(trial):continue
    i=u['id'];rho=draw[i,0,posterior[i]:posterior[i]+1];c=u['clock']
    for n in np.arange(math.floor((a-c['E'])/c['P'])-1,math.ceil((b-c['E'])/c['P'])+1):
     tc=predicted(rho,n)[0];idx=abs(t-tc)<c['d']+LC
     if not idx.any():continue
     dy=shape(t[idx]-tc,c['d'],n=23)*rho[0,-1]*1.e-6*c['sign']
     model[idx]+=mode*dy
   crowd=np.clip(z['CROWDSAP']or 1.,.15,1.)
   inputs.append((dict(z,q=q),t,s*(1.-model*crowd),f*(1.-model)))
  samples[k]=inputs
 return samples,history
def extract(root,rep,mode,ideal=False,strip=None):
 f,g=analog(root,rep,mode,ideal,strip)
 result,_=score(root,f,phases=4095,seed=9549317+rep)
 stat=[]
 for r in result['results']:
  same,rev=r['same'],r['opposite'];preferred=rev if mode<0 else same
  stat.append(dict(i=r['id'],n=r['events'],q=r['quarters'],active=r['active'],z=same['z'],sap=same['sap'],negative=same['z']< -3.,log=same['log_predictive_vs_zero'],test=same['passed'],reverse=rev['passed'],fail=preferred['fail'],p1=preferred['phase']['quarter']['upper'],p2=preferred['phase']['local']['upper']))
 return dict(replicate=rep,mode=mode,ideal=ideal,origin=sorted((k,q,d)for(k,q),d in g.items()),cases=stat)
def run(root,dest,n=12):
 out=[]
 for mode in (1.,-1.):
  out.append(extract(root,100,mode,True))
  print('high-SNR',mode,'signs',sum((t['z']*mode)>0. for t in out[-1]['cases']),'passed',sum(not t['fail']for t in out[-1]['cases']),flush=True)
 for i in range(n):
  for mode in (0.,.5,-.5,1.,-1.):
   a=extract(root,i,mode,False);out.append(a)
   print(i,mode,'active',sum(t['active']for t in a['cases']),'passed',sum(not t['fail']for t in a['cases']),'negative',sum(t['negative']for t in a['cases']),flush=True)
 b=json.dumps(out,separators=(',',':'),allow_nan=False).encode()
 with (dest/'rehearsal.json.gz').open('xb')as h:h.write(gzip.compress(b,mtime=0))
 s=model_input(root)[0];power=[]
 for r in s['clocks']:
  i=r['id'];agg=[]
  for m in (0.,.5,-.5,1.,-1.):
   l=[x['cases'][i]for x in out if not x['ideal']and x['mode']==m];assert len(l)==n
   counts=collections.Counter(k for t in l for k in t['fail'])
   agg.append(dict(mode=m,n=n,coverage=sum(t['active']for t in l),same=sum(t['test']for t in l),opposite=sum(t['reverse']for t in l),sign_z=np.quantile([t['z']for t in l],[.1,.5,.9]).tolist(),negative_z3=sum(t['negative']for t in l),failures=dict(counts)))
  power.append(dict(key=r['key'],modes=agg))
 save(dest/'rehearsal_summary.json',dict(synthetic=True,scope='Discovery-noise analog tests, 4095 shifts in each null only, approximate sensitivity. Real H receives 131071 shifts. Not a false positive probability calculation.',trials=power))
if __name__=='__main__':run(BASE,BASE/'forecast')
