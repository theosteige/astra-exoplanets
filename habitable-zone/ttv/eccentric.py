"""Discovery robustness to eccentricity, planetary spacing and low mass sensitivity.

This is an intentionally limited profile test. Each sampled hypothetical orbit
has e=0 or 0.05 along four apsidal directions, and other planets are on circular
orbits. Sampling a dynamic grid does not give a posterior for any of its maxima.
"""
from dynamical import *
def separated(px,e,m):
 # Test radial clearance above three mutual Hill radii using a reference two
 # 3-Earth-mass planet pair. This is a search prior, not a stability proof.
 a=px**(2/3);ac=np.asarray(m.koi_period)**(2/3)
 delta=abs(ac-a)-e*a
 hill=(a+ac)/2*(6*M0/(3*m.M.iloc[0]))**(1/3)
 return np.all(delta>3*hill)
def span(s,low,high,oversample=6,nphase=8):
 n=int(np.ceil((1/low-1/high)*1050*oversample))
 freqs=np.linspace(1/high,1/low,n+1)
 grid=[];raw=[]
 for px in 1/freqs:
  for ecc,ws in [(0,[0]),(.05,[0,90,180,270])]:
   if not separated(px,ecc,s.m):continue
   for w in ws:
    for i in range(nphase):
     phi=(i+.5)/nphase
     z=template(s.zz,s.ms,px,phi,ecc=ecc,omega=w)
     if z is None:continue
     grid.append((px,phi,ecc,w));raw.append(z)
 if not grid:return
 raw=np.stack(raw)
 X=raw@s.W.T
 strength=np.linalg.norm(X,axis=1)
 return ns(grid=np.array(grid),R=X/np.maximum(1.e-12,strength)[:,None],strength=strength,raw=raw)
def check_modes(s,h,q,w):
 ans=assess(s,h,1023)
 match=(h.grid[:,0]==ans['Px'])&(h.grid[:,1]==ans['phase'])
 score=h.R@(s.W@s.y);cl=np.clip(score,0,10*h.strength);gain=cl*(2*score-cl)
 i=int(np.argmax(gain));px,phi,e,om=h.grid[i]
 assert match[i]
 other=abs(h.grid[:,0]/px-1)>.05
 if other.any():j=int(np.argmax(np.where(other,gain,-np.inf)));ans.update(rival_gain=gain[j],rival_P=h.grid[j,0])
 ans.update(e=e,omega=om,frac_snr5_at3=np.mean(3*h.strength>=5),frac_snr5_at10=np.mean(10*h.strength>=5),max_30pc=3*np.quantile(h.strength,.7))
 for mode in ['clean','all']:
  ss=scope(clocks(q,w,mode=mode),w)
  if not ss:continue
  t=template(ss.zz,ss.ms,px,phi,ecc=e,omega=om,steps=42)
  if t is None:continue
  x=ss.W@t
  ans[mode+'_z']=x@(ss.W@ss.y)/np.linalg.norm(x)
 return ans
def simulate(s,h,low,high,seed):
 # Off-grid synthetic companions chosen *only* by the frequencies of known
 # planets and nominal HZ. Retain the discovery cadence, errors and gaps.
 # This trial cannot measure pipeline completeness on raw photometry.
 rng=np.random.default_rng(seed)
 freq=[]
 for o in s.zz:
  for ratio in [2.,1.5,4/3,3.,5/2,.5,2/3,.75]:
   for der in [-.013,.013]:
    p=o.p*ratio*(1+der)
    if low<p<high and separated(p,.025,s.m):freq.append(p)
 if not len(freq):return []
 out=[]
 for p in freq:
  phi=rng.random()
  for mass in [3.,10.]:
   t=template(s.zz,s.ms,p,phi,mass=mass,ecc=.025,omega=40.,steps=45)
   if t is None:continue
   x=s.W@t
   y=x[:,None]+s.W@(rng.standard_normal((len(x),12))*s.s[:,None])
   scores=h.R@y
   bound=h.strength[:,None]*10
   pro=np.clip(scores,0,bound)
   gain=pro*(2*scores-pro)
   j=gain.argmax(axis=0);j0=(h.R@x).argmax()
   out.append(dict(trueP=p,mass=mass,phase=phi,z0=np.linalg.norm(x),z_match=h.R[j0]@x,matchedP=h.grid[j0,0],draws=y.shape[1],passed=np.sum((np.max(gain,axis=0)>25)&(abs(h.grid[j,0]/p-1)<.05)),median_gain=np.median(np.max(gain,axis=0))))
 return out
def run():
 d,m,a=data();out=[];sims=[];t0=time.monotonic()
 g=pd.read_csv('dynamics_base.csv').query('role=="science"').sort_values('gain',ascending=False)
 for n in g.itertuples():
  w=m[m.num.eq(n.num)]
  q=d[d.KOI.isin(w.KOI)];s=scope(clocks(q,w),w)
  h=span(s,n.low,n.high)
  if not h:continue
  ans=check_modes(s,h,q,w)
  out.append(dict(num=n.num,KIC=n.KIC,**ans))
  sims.extend(dict(num=n.num,**r)for r in simulate(s,h,n.low,n.high,4192+n.num))
  pd.DataFrame(out).to_csv('eccentric.csv',index=False,float_format='%.10g')
  pd.DataFrame(sims).to_csv('injections.csv',index=False,float_format='%.10g')
  print('T',round(time.monotonic()-t0,1),n.num,len(h.grid),*(round(ans.get(k,np.nan),4) for k in ['Px','Mfit','gain','negative','wild','e','rival_gain','clean_z','all_z']),flush=True)
if __name__=='__main__':run()
