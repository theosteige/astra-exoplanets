"""Secondary empirical stress test, preserving all original signed results.

For a local event profile, estimate a typical residual at matching observing
hour on OTHER NIGHTS. Fit coefficients on ground discovery only. Bright and
dark windows receive identical treatment.
"""
from stress import *
import detect as detector
from scipy.ndimage import gaussian_filter1d,uniform_filter1d
from scipy.linalg import solve
from functools import lru_cache
FREQ=(1.,1/.99812,DAY)
def estimates(times,ids,phi,shape,values,h):
 # Derive expected signal at the same local phase within +/- 28 observing
 # days. Subtract each night before dividing by support.
 flat=ids*480+phi
 def avg(v):
  a=np.bincount(flat,weights=v,minlength=shape[0]*shape[1]).reshape(shape)
  # +/-28 nights, excluding that same night.
  nights=uniform_filter1d(a,57,axis=0,mode='constant')*57-a
  w=max(1.5,.14*h*20)
  return gaussian_filter1d(nights,w,axis=1,mode='wrap')[ids,phi]
 den=avg(np.ones_like(times));num=avg(values)
 return num/(np.maximum(0.,den)+7.)
def adjust(org,z,w,h):
 m=w>0.
 if not m.any():return org,z,w,dict(n=0)
 dates=org+np.flatnonzero(m)*STEP;ids=(np.floor(dates)-np.floor(dates.min())).astype(int)
 shape=ids.max()+1,480;v=z[m];ref=np.clip(v,-2.5,2.5)
 X=np.column_stack([estimates(dates,ids,np.rint(dates*freq*480).astype('int64')%480,shape,ref,h)for freq in FREQ])
 # Fit shrinkage by the same rule on both signs. The channel estimators
 # exclude the ground night but the three coefficients use all ground data.
 C=X.T@X;L=max(.065*np.trace(C),.002*len(v))
 theta=solve(C+np.eye(len(C))*L,X.T@ref,assume_a='pos')
 system=X@theta
 new=z.copy();new[m]-=system
 scale=max(1.,np.quantile(abs(new[m]),.80)/1.28155157)
 return org,new/scale,w/scale,dict(n=int(len(v)),theta=theta.tolist(),shrinkage=float(L),rms=float(np.sqrt(np.mean(system**2))),beta=float(scale))
def clean(t,f,s,h,window=2.1):
 org,z,w,beta=mapping(t,f,s,h,window)
 a,v,u,info=adjust(org,z,w,h)
 return a,v,u,beta*info.get('beta',1.)
def score(st,t,f,s):
 old=detector.mapping
 try:
  assert old is mapping
  detector.mapping=clean
  r=detector.detect(st,t,f,s)
 finally:detector.mapping=old
 return r
def one(st,base):
 key=st['key'];meta,t,f,s=read_approved(st,base);r=score(st,t,f,s)
 forced=[]
 if st['role']=='control':
  for p in table(D/'published.csv'):
   if p['SOURCE_ID']!=key:continue
   h=float(p['pl_trandur']);P=float(p['pl_orbper']);e=float(p['pl_tranmid'])-2457000.
   org,z,w,beta=clean(t,f,s,h)
   x,y,q=prediction(P,e,org,z,w)
   recovered=[]
   for i,v in enumerate(r['dip']):
    phase=abs(lag(P,v['E']-e))*24.;drift=abs(v['P']-P)*np.ptp(t)/P*24.
    if phase<=.5*h and drift<=h:recovered.append(i+1)
   forced.append(dict(planet=p['pl_name'],forced=metric(y,q),matches=recovered))
 return dict(key=key,index=int(st['index']),tic=st['tic'],star=meta['input_sha256'],array=meta['array_sha256'],**r,forced=forced)
def main():
 v=argparse.ArgumentParser();v.add_argument('--base',type=Path,default=D);v.add_argument('--compare',action='store_true')
 v.add_argument('--start',type=int,default=1);v.add_argument('--end',type=int,default=187)
 a=v.parse_args();assert __debug__ and access()and 1<=a.start<=a.end<=187
 dest=D/'dealiased';dest.mkdir(exist_ok=True);paths=source_sets(a.base)
 for st in list(table_rows().values())[a.start-1:a.end]:
  if availability(st,paths)not in ('primary','alternate'):continue
  key=st['key'];path=dest/(key+'.json')
  if path.exists()and not a.compare:continue
  start=time.monotonic();j=one(st,paths)
  if a.compare:assert load(path)==j,key
  else:record(path,j)
  top=[(sign,round(j[sign][0]['rank'],3),round(j[sign][0]['P'],5),round(j[sign][0]['Rp'],3))for sign in ['dip','bright']if j[sign]]
  print(st['index'],st['host']or key,top,[(g['planet'],round(g['forced']['z']or 0,2),g['matches'][:2])for g in j['forced']],round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':main()
