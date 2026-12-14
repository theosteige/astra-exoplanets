"""No-observation smoke test on synthetic white and idealized map pulses."""
from engine import *
import csv,time
def synthetic():
 rows=list(csv.DictReader((ROOT/'roster.csv').open()))
 rng=np.random.default_rng(165)
 i0=int(132./STEP);n=int(1450./STEP);center=(i0+.5*n)*STEP
 t=(i0+np.arange(n))*STEP
 results=[]
 for ii in range(4,10):
  r=rows[ii];total=0;cost=time.process_time()
  data=[]
  for h,lo,hi in bands(r):
   w=np.ones(n);z=rng.normal(0,1.,n)
   for j,k,pin,a,b,bins in intervals(r,lo,hi):
    ct0,points=one(z,w,a,b,h,j,k,pin,bins)
    total+=ct0
    data.extend(decode(y,i0,n,h)for y in points)
  print(r['KIC'],r['near'],round(time.process_time()-cost,3),total,len(data),round(max(q['rank']for q in data),3),flush=True)
 for j,k,pin,p in [(2,1,32.,65.25),(1,2,102.,52.2),(3,1,15.36,46.68),(5,3,28.6,48.19),(0,0,0.,55.25)]:
  for sign in [1,-1]:
   h=5.39;truth=dict(P=p,E=center+11.3,d=h/24.,j=j,k=k,inner=pin,A=.61*h/24.,B=-.37*h/24.)
   w=np.ones(n);z=np.zeros(n)
   for c in centers(truth):
    u=abs(t-c)/(h/24.);z+=sign*2.4*np.maximum(1.-u,0.)
   count,fit=one(z,w,p*.99,p*1.01,h,j,k,pin,11)
   top=decode(max(fit,key=lambda row:row[0]),i0,n,h)
   print('synthetic',sign,p,top['P'],top['E']-center,top['z'],top['A'],top['B'],flush=True)
   assert top['sign']==sign and abs(top['P']-p)<.015 and abs(top['E']-truth['E'])<.055
if __name__=='__main__':synthetic()
