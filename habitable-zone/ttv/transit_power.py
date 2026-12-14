"""Kepler Q13 through Q17 transiting-planet feasibility using metadata only."""
from prediction_capacity import *
from census import hz
import datetime
# Nominal observing spans, approximated to 1 day. Gaps or losses can only
# decrease the useful exposures. Day number = JD minus 2454900.
def day(d):return datetime.datetime.fromisoformat(d).toordinal()+1721424.5-2454900
CAL=[(13,'2012-03-29','2012-06-27'),(14,'2012-06-28','2012-10-03'),(15,'2012-10-05','2013-01-11'),(16,'2013-01-12','2013-01-17'),(16,'2013-01-29','2013-04-08'),(17,'2013-04-09','2013-05-02'),(17,'2013-05-07','2013-05-11')]
def available(kic):
 a=load(P/'availability.json')[str(kic)]
 return [(q,day(l),day(h)+1.)for q,l,h in CAL if a.get(str(q))]
def qid(kic,t):
 return next((q for q,l,h in available(kic)if l<=t<h),0)
def estimates(w,p,n,rad=None,mass=None,dilution=1):
 r=rad or w.R;m=mass or w.M
 # b=0, no grazing and no limb correction. Planet radius neglected for duration.
 hours=24*p/np.pi*np.arcsin(.00465047*r/(m*(p/365.256)**2)**(1/3))
 noise=float(np.exp(np.interp(np.log(hours),np.log([1.5,3.,6.,12.]),np.log([w.rrmscdpp01p5,w.rrmscdpp03p0,w.rrmscdpp06p0,w.rrmscdpp12p0]))))
 out=dict(n=int(n),duration_hr=hours,cdpp=noise,dilution=dilution)
 for a,key in [(1,'1'),(1.6,'16'),(2.5,'25')]:
  depth=dilution*1.e6*(a*.0091577/r)**2;out['ppm'+key]=depth;out['z'+key]=depth/noise*np.sqrt(n)
 return out
def hidden(s,x):
 bodies=[]
 for j,o in enumerate(s.zz):
  peri=o.p*(1+x[2*j+1]/(500*1440));center=o.t0+(x[j*2]+x[j*2+1]*(o.t0-550)/500)/1440.
  bodies.append((peri,s.ml[j],0.,0.,(90.+360*(40.-center)/peri)%360.,j))
 px,phase,mass,h,k=map(float,x[4:9]);w=np.degrees(np.arctan2(k,h))
 bodies.append((px,mass,np.hypot(h,k),w,(90.+360*((40.-550)/px-phase)-w)%360.,-1))
 bodies.sort();j=next(i for i,v in enumerate(bodies)if v[-1]==-1)
 raw=ttvfast.ttvfast([ttvfast.models.Planet(mu*M0,p,e,90.,0.,w,ma)for p,mu,e,w,ma,j in bodies],s.ms,40.,bodies[0][0]/50.,1600.)['positions']
 return np.asarray([tm for i,tm in zip(raw[0],raw[2])if i==j and tm>0])
def transit(analysis):
 result=[]
 w=analysis[analysis.num.eq(2529)].iloc[0]
 for r in load('challenge.json'):
  if r['init']not in (91.165,101.016,34.2,143.818,115.0,49.0):continue
  s=prepare(r['mode']);x=np.asarray(r['xo'])
  J=numeric(s,x,evaluate); cov=np.linalg.pinv(J.T@J)
  centers=np.array([t for t in hidden(s,x)if 1090<t<1530])
  def nearest(s,y):
   t=hidden(s,y);return t[np.argmin(abs(t[None,:]-centers[:,None]),axis=1)]
  B=numeric(s,x,nearest);sigma=np.sqrt(np.diag(B@cov@B.T))
  h=[qid(w.KIC,t)for t in centers]
  ans=estimates(w,r['P'],sum(j>0 for j in h))
  out=dict(num=2529,KIC=int(w.KIC),source=r['mode'],period=r['P'],m=r['mass'],optimistic=bool(w.P_in<=r['P']<=w.P_out),centers=centers.tolist(),sigma_days=sigma.tolist(),quarters=h,**ans)
  result.append(out)
 return result
def trial_phase(p,phi,e=0.,omega=0.):
 w=np.deg2rad(omega)
 f=np.pi/2-w
 E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2))
 m=E-e*np.sin(E)
 t=550+p*(phi+(m+w-np.pi/2)/(2*np.pi))
 t+=p*np.ceil((1090.-t)/p)
 return np.arange(t,1530.,p)
def main():
 d=pd.read_csv(P/'all_koi.csv').drop_duplicates('KIC')
 out=transit(d)
 for stage in ('base','clean','eccentric'):
  q=pd.read_csv('eccentric.csv'if stage=='eccentric'else'dynamics_'+stage+'.csv')
  for n in [1422,3444,1596,886,904,1426]:
   v=q[q.num.eq(n)]
   if not len(v):continue
   z=v.iloc[0];w=d[d.num.eq(n)].iloc[0]
   t=trial_phase(z.Px,z.phase,z.get('e',0.),z.get('omega',0.))
   h=[qid(w.KIC,u)for u in t]
   # For Kepler-296A, make binary sensitivity explicit, 0.75 flux fraction is an illustration.
   ex=dict(rad=.480,mass=.498,dilution=.75)if n==1422 else {}
   a=estimates(w,z.Px,sum(j>0 for j in h),**ex)
   out.append(dict(num=n,KIC=int(w.KIC),source='screen_'+stage,period=z.Px,m=z.Mfit,optimistic=bool(w.P_in<=z.Px<=w.P_out),centers=t.tolist(),quarters=h,**a))
 save('transit_capacity.json',out)
 for o in out:
  if o['num']in (2529,1422,3444):print(o['num'],o['source'],*(round(o[k],2)for k in ['period','m','n','duration_hr','z16','z25']),round(float(np.median(o.get('sigma_days',[np.nan]))),2))
 print('HZ Kepler-296A resolved nominal',hz([3740.],[.48**2*(3740./5772.)**4],[.498]).ravel())
if __name__=='__main__':main()
