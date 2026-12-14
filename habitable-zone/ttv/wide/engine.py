"""Linear and resonant offset proposals. Inputs to grid are standardized per-transit maps."""
from pathlib import Path
import numpy as np,math,ctypes as ct,subprocess,functools,tempfile
ROOT=Path(__file__).resolve().parent
STEP=.02043360/2.
WIDTHS=(1.40,1.96,2.75,3.85,5.39,7.54,10.56,14.78,20.7)
RATIOS=((5,4),(4,3),(3,2),(2,1),(4,5),(3,4),(2,3),(1,2),(3,1),(5,3),(1,3),(3,5))
SMOOTH=()
def bands(r):
 a,b,rad,mass=[float(r[u])for u in ('pmin','pmax','R','M')]
 for h in WIDTHS:
  lo=max(a,(h/1.44/(1.816*rad))**3*mass);hi=min(b,(h/.44/(1.816*rad))**3*mass)
  if hi<=lo:continue
  yield h,lo,hi
def open_zones(r,lo,hi):
 # Excise direct collisions with every previously recognized planetary orbit.
 bands=[(lo,hi)]
 if not int(r['science']):return bands
 if str(r['KIC'])=='7603200':
  center=94.1053801;a,b=center*.965,center*1.035
  bands=[(x,y)for u,v in bands for x,y in [(u,min(a,v)),(max(b,u),v)]if y>x]
 for per in map(float,r['periods'].split()):
  a,b=per/1.22,per*1.22
  bands=[(x,y)for u,v in bands for x,y in [(u,min(a,v)),(max(b,u),v)]if y>x]
 return bands
def intervals(r,lo,hi):
 for low,high in open_zones(r,lo,hi):
  yield 0,0,0.,low,high,34
  for p in map(float,r['periods'].split()):
   for j,k in RATIOS:
    q=j*p/k
    half=.035 if abs(j-k)==1 else .016
    if min(high,(1.+half)*q)>max(low,(1.-half)*q):
     yield j,k,p,max(low,(1.-half)*q),min(high,(1.+half)*q),9
  if int(r['science'])and low<min(178.,high):
   for T in SMOOTH:yield 0,1,T,low,min(178.,high),10
@functools.lru_cache(None)
def lib():
 with tempfile.TemporaryDirectory(prefix='resonance_cc_')as td:
  name=Path(td)/'train.so'
  subprocess.run(['cc','-std=c99','-O3','-fPIC','-shared',str(ROOT/'train.c'),'-o',str(name),'-lm'],check=True)
  m=ct.CDLL(str(name))
 x=ct.c_void_p;i=ct.c_int;d=ct.c_double
 m.grid.argtypes=[x,x,i,d,d,d,i,i,d,i,x];m.grid.restype=ct.c_int64
 m.refine.argtypes=[x,x,i,d,d,d,i,x];m.refine.restype=None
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
