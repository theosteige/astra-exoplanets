"""Exploratory known-anchor timing test at exactly the discovery Fourier modes. No test visits."""
from reference import *
from design import save
from itertools import product
from collections import Counter
def scatter(x):return float(np.median(np.abs(x-np.median(x))))*1.4826
def records(root,k,v,ap):
 P,E,H,depth=(float(v[a])for a in ['koi_period','koi_time0bk','koi_duration','koi_depth'])
 dur=H/24.;eps=1./1440.;table=[]
 for meta,t,pdc,sap,noise,*_ in isolate(k,root/'derived',P):
  flux=pdc if ap=='PDC'else sap
  dev=np.diff(flux)[np.diff(t)<1.1*LC]
  if len(dev)<50:continue
  nominal=max(.85*scatter(dev)/np.sqrt(2.),2.)
  for n in range(math.floor((t[0]-E)/P)-1,math.ceil((t[-1]-E)/P)+2):
   cen=E+n*P;ind=np.abs(t-cen)<3.25*dur
   lag=t[ind]-cen;y=flux[ind]
   if len(lag)<16 or np.sum(abs(lag)<.5*dur)<4 or min(sum(lag<-.55*dur),sum(lag>.55*dur))<4:continue
   u=lag/dur;X=np.array([np.ones(len(lag)),u,u*u,shape(lag,dur)]).T
   # Project out every event's amplitude and local baseline separately.
   g=depth*(shape(lag-eps,dur)-shape(lag+eps,dur))/(2.*eps)
   yt=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
   ht=g-X@np.linalg.lstsq(X,g,rcond=None)[0]
   sd=max(nominal,scatter(yt[abs(u)>.65]))
   I=ht@ht/sd**2
   if not np.isfinite(I)or I<1.:continue
   table.append([cen,n,float(meta['q']),I,ht@yt/sd**2])
 a=np.asarray(table);assert len(a)>8
 return a
def run(root):
 catalogue=rows(BASE/'kois.csv');ds=rows(root/'evidence_stress.csv')
 directions=[x for x in ds if int(x['k']) and float(x['amp_h'])>.05]
 print("Phases including nontransiting anchors",len(directions))
 out=[];tables={}
 for r in directions:
  k=int(r['KIC']);q=load(root/f'scan/{k}.json')[r['group']][int(r['idx'])]
  j,num,P,E,A,B,pa=(q[c]for c in ['j','k','P','E','A','B','inner'])
  v=next((x for x in catalogue if int(x['kepid'])==k and abs(float(x['koi_period'])/pa-1.)<1e-7),None)
  if v is None:
   assert k==10318874 and abs(pa-820.3)<.001
   print('No transit anchor for published 38.23-day nontransiting hypothesis',r['key']);continue
  freq=num/pa-j/P
  for ap in ['PDC','SAP']:
   key=(k,pa,ap)
   if key not in tables:tables[key]=records(root,k,v,ap)
   T,orbit,quarter,I,S=tables[key].T
   wt=np.sqrt(I);y=S/wt;Q=np.array([wt,wt*(T-840.)/700.]).T
   phase=2.*math.pi*(T-E)*freq
   m=-(A*np.sin(phase)+B*np.cos(phase))/math.hypot(A,B)
   def proj(t):return t-Q@np.linalg.lstsq(Q,t,rcond=None)[0]
   v0=proj(y);h=proj(wt*m);err=1./np.linalg.norm(h);z=err*(h@v0)
   spread=max(1.,float(np.sqrt((v0@v0)/(len(v0)-2))))
   # Quarter sign flips are descriptive. There is no claim of exact exchangeability.
   bins=sorted(set(quarter))
   components=np.array([err*(h[quarter==i]@v0[quarter==i])for i in bins])
   assert abs(components.sum()-z)<1e-8
   grid=np.array(list(product((-1.,1.),repeat=len(bins))))@components
   prob=float(np.mean(np.abs(grid)>=abs(z)-1.e-8))
   synthetic=err*h@proj(wt*m*10./1440.)
   assert abs(synthetic*err*1440.-10.)<1.e-7
   out.append(dict(key=r['key'],sign=q['sign'],anchor=v['kepler_name'],channel=ap,epoch_count=len(y),quarters=len(bins),P=P,superperiod=1./abs(freq),amp_h=24*math.hypot(A,B),anti_min=z*err*1440.,stderr_min=err*1440.*spread,z=z/spread,flip_two=prob,bonf=min(1.,len(directions)*2*prob),ideal_ten_min=synthetic))
 if out:save(root/'anchor_test.csv',out)
 else:(root/'anchor_test.csv').write_text('key,sign,anchor,channel,epoch_count,quarters,P,superperiod,amp_h,anti_min,stderr_min,z,flip_two,bonf,ideal_ten_min\n')
 print(len(out)//2,'anchored trial phases per flux type, slopes and per-event local shape projected out. Timing estimates in minutes.')
 for row in sorted(out,key=lambda v:v['flip_two'])[:6]:
  print(row['key'],row['channel'],row['epoch_count'],*[round(row[q],5)for q in ['anti_min','stderr_min','z','flip_two','bonf']])
if __name__=='__main__':run(BASE)
