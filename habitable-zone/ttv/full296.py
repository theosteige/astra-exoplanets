"""Kepler-296 five-planet null versus multiple hypothetical sixth-planet orbits.

All event rows remain in discovery. Stellar parameters follow the published
primary-star model. Known masses here are sensitivity probes, not measurements.
"""
from minority import *
class System:
 def __init__(self,mode='base',ms=.498,mu=1.,es=.035,steps=23):
  d,m,a=data();self.mode=mode;self.ms=ms;self.es=es;self.steps=steps
  self.masses=[5.*mu,3.5*mu,6.*mu,3.*mu,4.*mu];self.clocks=[]
  for k in (1422.01,1422.03,1422.02,1422.05,1422.04):
   q=d[d.KOI.eq(k)]
   if k==1422.03:
    w=m[m.KOI.eq(k)].iloc[0]
    self.clocks.append(ns(ko=k,n=0,p=w.koi_period,t0=w.koi_time0bk-67.))
    continue
   if mode!='all':q=q[q.Over.eq(0)]
   if mode=='clean':q=q[q.Out.eq(0)&q['f_O-C'].isna()]
   if mode=='quality':q=q[(q.Out.astype(int)&57)==0]
   if mode=='delete11' and k==1422.04:q=q[q.N.ne(11)]
   o=obs(q);o.tobs=o.t+q['O-C'].to_numpy()/1440;o.expected=o.t0+o.p*o.k
   o.noise=o.e*max(1.,mad(np.diff(o.r/o.e))/np.sqrt(2))**.6
   self.clocks.append(o)
  self.count=sum(o.n for o in self.clocks)
  self.K=8
 def theta(self,x):
  pos=0;bl=[]
  for j,o in enumerate(self.clocks):
   if o.n:
    I,D=x[pos:pos+2];pos+=2
   else:I=D=0.
   h,k=x[8+2*(j-2):10+2*(j-2)]if j>=2 else(0.,0.)
   e=np.hypot(h,k);w=np.arctan2(k,h);f=np.pi/2-w
   E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2));M=np.degrees(E-e*np.sin(E))
   p=o.p*(1+D/(500*1440));t=o.t0+(I+D*(o.t0-550)/500)/1440
   mass=self.masses[j]*np.exp(x[14+j-2] if j>=2 else 0.)
   bl.append((p,mass,e,np.degrees(w),(M+360*(40.-t)/p)%360,j))
  if len(x)>17:
   p,phi,mass,h,k=x[17:22];w=np.degrees(np.arctan2(k,h));e=np.hypot(h,k)
   bl.append((p,mass,e,w,(90.+360*((40.-550)/p-phi)-w)%360,-1))
  return sorted(bl)
 def events(self,x,steps=None,stop=1108.):
  bl=self.theta(x);dt=bl[0][0]/(steps or self.steps)
  z=ttvfast.ttvfast([ttvfast.models.Planet(mu*M0,p,e,90.,0.,w,M)for p,mu,e,w,M,j in bl],self.ms,40.,dt,stop)['positions']
  try:n=z[2].index(-2.)
  except ValueError:n=next((i for i,t in enumerate(z[2])if t<=0.),len(z[2]))
  ii=np.asarray(z[0][:n]);t=np.asarray(z[2][:n])
  return {j[-1]:t[ii==k]for k,j in enumerate(bl)}
 def raw(self,x,steps=None):
  q=self.events(x,steps)
  out=[]
  for j,o in enumerate(self.clocks):
   if not o.n:continue
   if not len(q[j]):return np.full(self.count,1e5)
   v=q[j];r=np.searchsorted(v,o.expected);lo=(r-1).clip(0,len(v)-1);hi=r.clip(0,len(v)-1)
   t=v[np.where(abs(v[lo]-o.expected)<abs(v[hi]-o.expected),lo,hi)]
   if not np.isfinite(t).all()or np.max(abs(t-o.expected))>.15*o.p:return np.full(self.count,1.e5)
   out.append((o.tobs-t)*1440/o.noise)
  return np.concatenate(out)
 def residual(self,x):
  return np.r_[self.raw(x),x[8:14]/self.es,x[14:17]/.53,x[20:22]/.05]
 def retime(self,x):
  for _ in range(3):
   v=self.raw(x);i=j=0
   for o in self.clocks:
    if not o.n:continue
    A=np.column_stack([np.ones(o.n),(o.expected-550)/500])/o.noise[:,None]
    x[j:j+2]+=np.linalg.lstsq(A,v[i:i+o.n],rcond=None)[0]
    i+=o.n;j+=2
  return x
 def setup(self,seed):
  lo=[-1600.]*8+[-.105]*6+[-1.4]*3;hi=[1600.]*8+[.105]*6+[1.4]*3
  x=np.zeros(17);scale=[20.]*8+[.015]*6+[.4]*3;dd=[.03]*8+[.000003]*6+[.00005]*3
  if seed is not None:
   p,phi,m,h,k=seed
   x=np.r_[x,seed];lo+=[.985*p,phi-.25,.03,-.105,-.105];hi+=[1.015*p,phi+.25,25.,.105,.105]
   scale+=[.12,.025,2.,.015,.015];dd+=[.000015,.000002,.001,.000002,.000002]
  return self.retime(x),np.asarray(lo),np.asarray(hi),np.array(scale),np.array(dd)
 def fit(self,seed=None,loss='linear',n=53):
  x,lo,hi,scale,dd=self.setup(seed)
  def jac(x):
   z=self.residual(x)
   return np.column_stack([(self.residual(x+d)-z)/u for d,u in zip(np.diag(dd),dd)])
  fit=least_squares(self.residual,x,bounds=(lo,hi),jac=jac,x_scale=scale,ftol=1e-5,xtol=1e-7,max_nfev=n,loss=loss,f_scale=2.)
  x=fit.x;r=self.raw(x,steps=46);u=self.raw(x,steps=23);profile=fit.fun@fit.fun
  cov=np.linalg.pinv(fit.jac.T@fit.jac)
  contributions=[];start=0
  for o in self.clocks:
   if not o.n:continue
   contributions.append(float(np.sum(r[start:start+o.n]**2)))
   start+=o.n
  obj=dict(mode=self.mode,ms=self.ms,mu_scale=self.masses[0]/5.,loss=loss,n=self.count,cost=2*fit.cost,profile=profile,chi=r@r,parts=contributions,nfev=fit.nfev,converged=bool(fit.success),dif23_46=float(np.max(abs(u-r))),x=x.tolist(),g0=seed,formal_sd=np.sqrt(np.diag(cov)).tolist(),mass0=[z[1]for z in self.theta(x)],ecc0=[z[2]for z in self.theta(x)])
  if seed is not None:
   obj.update(P=x[17],phase=x[18],mass=x[19],Merr=np.sqrt(cov[19,19]),Perr=np.sqrt(cov[17,17]))
  return obj
def run():
 st=time.monotonic()
 seq=load('minority.json')
 seeds=[v['x'][4:]for v in seq if v['num']==1422 and v['mode']=='base']
 seeds.sort(key=lambda z:z[0])
 result=[]
 for mode,loss in [('base','linear'),('clean','linear'),('base','soft_l1'),('all','linear')]:
  s=System(mode)
  for seed in [None,*seeds]:
   r=s.fit(seed,loss)
   if seed is None:base=r
   else:r.update(gain=base['chi']-r['chi'],gain_profile=base['profile']-r['profile'],gain_cost=base['cost']-r['cost'],gain_parts=(np.array(base['parts'])-r['parts']).tolist())
   result.append(r);save('full296.json',result)
   print('T',round(time.monotonic()-st,2),mode,loss,r['converged'],r['nfev'],np.round([r.get(k,np.nan)for k in ['P','mass','Merr','chi','gain','gain_cost','dif23_46']],3).tolist(),np.round(r.get('gain_parts',r['parts']),2).tolist(),flush=True)
if __name__=='__main__':run()
