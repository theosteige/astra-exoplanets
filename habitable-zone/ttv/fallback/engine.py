"""Exhaustive linear proposals. Inputs to grid are standardized per-transit maps."""
from pathlib import Path
import numpy as np,math,ctypes as ct,subprocess,functools,tempfile
ROOT=Path(__file__).resolve().parent
STEP=.02043360/2.
WIDTHS=(1.40,1.96,2.75,3.85,5.39,7.54,10.56,14.78,20.7)
def bands(r):
 a,b,rad,mass=[float(r[u])for u in ('pmin','pmax','R','M')]
 for h in WIDTHS:
  lo=max(a,(h/1.44/(1.816*rad))**3*mass);hi=min(b,(h/.44/(1.816*rad))**3*mass)
  if hi<=lo:continue
  yield h,lo,hi
@functools.lru_cache(None)
def lib():
 with tempfile.TemporaryDirectory(prefix='drift_cc_')as td:
  name=Path(td)/'train.so'
  subprocess.run(['cc','-std=c99','-O3','-fPIC','-shared',str(ROOT/'train.c'),'-o',str(name),'-lm'],check=True)
  m=ct.CDLL(str(name))
 x=ct.c_void_p;i=ct.c_int;d=ct.c_double
 m.grid.argtypes=[x,x,i,d,d,d,i,i,d,i,x];m.grid.restype=ct.c_int64
 m.refine.argtypes=[x,x,i,d,d,d,i,x];m.refine.restype=None
 m.warp.argtypes=[x,x,i,d,d,d,i,x,x];m.warp.restype=ct.c_int64
 return m
def one(z,w,p0,p1,h,j,k,pin,bins):
 n=len(z);assert w.shape==z.shape and w.dtype==z.dtype==np.float64 and z.flags.c_contiguous and w.flags.c_contiguous
 out=np.zeros((bins,4,2,16));a=z.ctypes.data;b=w.ctypes.data;d=h/(24*STEP)
 assert p0/STEP>n/500.
 count=lib().grid(a,b,n,p0/STEP,p1/STEP,d,j,k,pin/STEP,bins,out.ctypes.data);assert count>=0
 valid=out.reshape(-1,16);valid=valid[valid[:,0]>3.35]
 if len(valid):lib().refine(a,b,n,p0/STEP,p1/STEP,d,len(valid),valid.ctypes.data)
 return count,valid
def decode(y,i0,n,h):
 z,p,e,a,b,j,k,pin,raw,omit,full,depth,err,num,supp,s=y.tolist()
 return dict(P=p*STEP,E=(i0+.5*n+e)*STEP,d=h/24.,A=a*STEP,B=b*STEP,j=int(j),k=int(k),inner=pin*STEP,sign=int(s),rank=z,z=raw,omit=omit,full=full,ppm=depth,err=err,events=int(num),support=int(supp))
def times(row,m):
 p=row['P'];out=row['E']+m*p
 if row.get('k'):
  arg=2.*np.pi*m*(p*row['k']/row['inner']-row['j'])
  out+=row['A']*np.sin(arg)+row['B']*np.cos(arg)
 return out
def centers(row,left=120.,right=1600.):
 p=row['P'];e=row['E']
 m=np.arange(math.floor((left-e)/p)-1,math.ceil((right-e)/p)+2)
 t=times(row,m)
 return t[(t>=left)&(t<=right)]
def distinct(x,y,limit=.6):
 if y['sign']!=x['sign']:return True
 if abs(x['P']/y['P']-1)>.025:return True
 a=centers(x);b=centers(y)
 if not len(a)or not len(b):return True
 sep=np.min(abs(a[:,None]-b),axis=1)
 return np.mean(sep<limit*max(x['d'],y['d']))<.65
def ranked(candidates,sign,limit=18):
 out=[]
 for x in sorted([t for t in candidates if t['sign']==sign],key=lambda t:-t['rank']):
  if all(distinct(x,y)for y in out):out.append(x)
  if len(out)>=limit:break
 return out
def discover(data,r):
 from filtering import maps
 raw={'linear':[],'smooth':[]};checks=[];total={key:0 for key in ('linear','broad','smooth')}
 for h,p0,p1 in bands(r):
  i0,z,w=maps(data,h/24.);n=len(z)
  if not np.any(w>0.):checks.append(dict(h=h,lo=p0,hi=p1,no_map=True));continue
  assert np.isfinite(z).all()and np.isfinite(w).all()
  group=[]
  for label,width in [('linear',h),('broad',1.76*h)]:
   if label=='linear':zz,ww=z,w
   else:
    j0,zz,ww=maps(data,width/24.);assert j0==i0 and len(zz)==n
    assert np.isfinite(zz).all()and np.isfinite(ww).all()
   count,peaks=one(zz,ww,p0,p1,width,0,0,0.,34)
   total[label]+=count
   if label=='linear':raw[label].extend(decode(y,i0,n,h)for y in peaks)
   for sign in [1,-1]:
    pool=peaks[peaks[:,15]==sign]
    group.extend(pool[np.argsort(-pool[:,0],kind='stable')[:60]])
   checks.append(dict(h=width,lo=p0,hi=p1,label=label,count=count,peaks=len(peaks)))
  if not group:continue
  seed=np.ascontiguousarray(group,dtype=np.float64);out=np.zeros_like(seed)
  count=lib().warp(z.ctypes.data,w.ctypes.data,n,p0/STEP,p1/STEP,h/(24.*STEP),len(seed),seed.ctypes.data,out.ctypes.data)
  assert count>=0
  valid=out[out[:,0]>3.35]
  total['smooth']+=count
  raw['smooth'].extend(decode(y,i0,n,h)for y in valid)
  checks.append(dict(h=h,lo=p0,hi=p1,label='smooth',seeds=len(seed),count=count,peaks=len(valid)))
 return raw,checks,total
