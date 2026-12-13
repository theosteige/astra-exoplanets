"""Signed search in discovery campaigns. The C++ kernel handles exposure integration and cycle trials."""
from acquire import *
import numpy as np,ctypes as c,subprocess
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d as smooth
from scipy.fft import rfft,next_fast_len
from math import ceil
CAD=.02043348
STEP=CAD/3
KEYS='rank_score period epoch duration mes depth nev n2 drop chi parity leverage minz maxz mincov nc rms k first last'.split()
SRC=Path(__file__).resolve().parent
def mad(x):return 1.4826022185*np.median(abs(x-np.median(x)))
def phase(t,p,e):return (t-e)-p*np.rint((t-e)/p)
@lru_cache()
def code():
 src=SRC/'sequence_k2.cpp';lib=Path('tmp/sequence_k2.so').resolve();lib.parent.mkdir(exist_ok=True)
 if not lib.exists()or lib.stat().st_mtime<src.stat().st_mtime:
  subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-fPIC','-shared',str(src),'-o',str(lib)],check=True)
 k=c.CDLL(str(lib));V,I,X=c.c_void_p,c.c_int,c.c_double
 k.filter_k2.argtypes=[V,V,I,X,X,I,X,X,X,V];k.filter_k2.restype=I
 k.scan_k2.argtypes=[V,I,V,I,X,X,X,X,X,X,I,V];k.scan_k2.restype=I
 return k
def series(b):
 assert b.startswith(b'BJD - 2454833, Corrected Flux')
 a=np.fromstring(b.split(b'\n',1)[-1].replace(b'\n',b' ').strip().rstrip(b','),sep=',',dtype=float).reshape(-1,2)
 a=a[np.isfinite(a).all(axis=1)&(a[:,1]>0)]
 if len(a)<100:return None
 if np.any(np.diff(a[:,0])<=0):raise ValueError('K2 times are not increasing')
 return np.ascontiguousarray(a[:,0]),np.ascontiguousarray((a[:,1]/np.median(a[:,1])-1)*1e6)
def raw(r):
 for camp in r.train:
  b,q=retrieve(r.epic,camp)
  sf=series(b)
  if sf is None:continue
  yield camp,*sf,q
@lru_cache()
def history():
 rows={}
 for x in csv.DictReader((D/'history.csv').open()):
  if not x['pl_orbper'] or not x['pl_tranmid']:continue
  key=int(x['epic']);p=float(x['pl_orbper']);e=float(x['pl_tranmid'])-2454833.
  if abs(e)>100000:e=float(x['pl_tranmid'])
  h=float(x['pl_trandur']or 0.)
  if p<=0 or abs(e)>50000:continue
  rows.setdefault(key,[])
  if any(abs(q/p-1)<.001 and abs(phase(e,p,d))<.1 for q,d,z in rows[key]):continue
  if h<.2 or h>14:h=np.clip(.7*sample()[key].dur_h*(p/sample()[key].prg)**(1/3),.8,5.)
  rows[key].append((p,e,h/24))
 return rows
def masked(r,t,y):
 keep=np.isfinite(y)
 if r.known=='True'and not r.control:
  for p,e,d in history().get(r.epic,[]):
   keep&=abs(phase(t,p,e))>min(.19*p,1.07*d+.009)
 return t[keep],y[keep]
def fast_rotation(t,y,sig):
 # Strong, rapidly varying starspots can overwhelm local trends. Work with clipped
 # values for period identification, never use the candidate train to estimate phase.
 ngrid=np.rint((t-t[0])/CAD).astype(int)
 n=next_fast_len(ngrid[-1]*5+5)
 b=y.copy();peaks=[]
 for j in range(3):
  sd=max(sig,mad(b))
  h=np.clip(b,-4.5*sd,4.5*sd)
  a=2*abs(rfft(np.bincount(ngrid,weights=h-h.mean()),n=n))/len(t)
  a[:max(1,int(n*CAD/2.5))]=0
  a[int(12*n*CAD):]=0
  m=int(a.argmax())
  if a[m]<max(.25*sig,.16*sd):break
  q=a[m-1:m+2]
  v=m+np.clip(.5*(q[2]-q[0])/max(2*q[1]-q[0]-q[2],1.e-15),-.5,.5)
  period=n*CAD/v
  peaks.append((float(period),float(a[m]/sig)))
  F=2*np.pi*(t-t[0])/period
  B=np.column_stack([np.sin(F),np.cos(F),np.sin(2*F),np.cos(2*F),np.sin(3*F),np.cos(3*F)])
  fit=np.linalg.lstsq(B,h,rcond=None)[0]
  b-=B@fit
 return b,peaks
def prep(t,y,rotation=True):
 t=np.ascontiguousarray(t);ym=np.median(y);y=y-ym
 gap=np.diff(t)<1.5*CAD
 if gap.sum()<100:return None
 sig=max(8.,mad(np.diff(y)[gap])*.70710678)
 # Symmetric local trend with one robust reweighting pass. The transit search
 # itself projects out a quadratic within each small template neighborhood.
 j=np.rint((t-t[0])/CAD).astype(int)
 def mean(h,w):
  return (smooth(np.bincount(j,weights=h*w),16.,mode='constant')/
       np.maximum(.002,smooth(np.bincount(j,weights=w),16.,mode='constant')))[j]
 yy=np.clip(y,-8.*max(sig,mad(y)),8.*max(sig,mad(y)))
 base=mean(yy,np.ones_like(yy))
 d=y-base
 z=np.maximum(sig,mad(d))
 w=1/(1.+(d/(4*z))**4)
 base=mean(y,w)
 z=y-base
 z-=np.median(z)
 rot=[]
 if rotation:z,rot=fast_rotation(t,z,sig)
 sig=max(8.,mad(np.diff(z)[gap])*.70710678)
 # Symmetric winsorization to protect the search from a single extreme cadence.
 # Refit candidates on the original unsmoothed and uncapped time series.
 z=np.clip(z,-9.*sig,9.*sig)
 return t,np.ascontiguousarray(z),sig,rot
def templates(v,camp,ref,size,d):
 t,y,sig,rot=v
 start=max(int((t[0]-ref)/STEP)-1,0);end=min(ceil((t[-1]-ref)/STEP)+2,size)
 a=np.empty((end-start,4))
 ok=code().filter_k2(t.ctypes.data,y.ctypes.data,len(t),sig,ref+STEP*start,end-start,STEP,d,CAD,a.ctypes.data)
 if not ok:return None
 a0,w,cov,scatter=a.T
 valid=w>0
 if valid.sum()<90:return None
 wid=max(.94,mad((a0*w)[valid]))
 # Local residual scatter guards against nearby flares. Calibrate red noise against
 # the entire campaign at exactly the trial duration, identically in both signs.
 w/=wid*np.maximum(1.,np.minimum(6.,scatter/1.45))
 z=a0*w
 return start,end,z,w,cov,scatter
def scan(segs,r,ns=45,top=10):
 if not segs:return []
 ref=segs[0][1][0][0]
 size=int(round((segs[-1][1][0][-1]-ref)/STEP))+1
 if not 100<size<500000:raise ValueError(size)
 pmin,pmax=r.pmin,r.pmax
 if r.control:pmin,pmax=1.27,78.
 full=np.zeros((size,5));rows=[]
 for scale in [.48,.68,.94,1.22,1.59,2.05]:
  d=max(CAD*1.45,r.dur_h/24*scale)
  lo=max(pmin,r.prg*(d*24/(1.53*r.dur_h))**3)
  hi=min(pmax,r.prg*(d*24/(.28*r.dur_h))**3)
  if hi<=lo:continue
  full.fill(0.)
  for camp,seg in segs:
   a=templates(seg,camp,ref,size,d)
   if a is None:continue
   start,end,z,w,cov,sc=a
   sl=full[start:end];sl[:,0]=z;sl[:,1]=w;sl[:,2]=cov;sl[:,3]=sc;sl[:,4]=camp
  for sg in (1,-1):
   z=full[:,0]*sg
   ix=find_peaks(z,height=2.20,distance=max(2,int(.72*d/STEP)))[0]
   ix=ix[(full[ix,2]>.54)&(full[ix,3]<4)]
   if len(ix)<2:continue
   if len(ix)>ns:ix=np.sort(ix[np.argsort(-z[ix])[:ns]])
   ix=np.ascontiguousarray(ix,'i4')
   result=np.zeros((top*2,len(KEYS)))
   n=code().scan_k2(full.ctypes.data,size,ix.ctypes.data,len(ix),ref,STEP,d,lo,hi,float(sg),top,result.ctypes.data)
   if n==0:continue
   for rec in result[result[:,0]>0]:
    v=dict(zip(KEYS,map(float,rec)));P=v['period']
    v.update(sign=sg,rp=r.r*109.076*np.sqrt(v['depth']*1e-6),flux=r.lum/((P/365.256)**(4/3)*r.mass**(2/3)),dratio=v['duration']*24/r.dur_h/(P/r.prg)**(1/3))
    rows.append(v)
 picks=[]
 for sg in (1,-1):
  for two in (False,True):
   a=sorted((s for s in rows if s['sign']==sg and (s['nev']==2)==two),key=lambda u:-u['rank_score'])
   keep=[]
   for v in a:
    h=.55*v['duration']
    if any(abs(b['first']-v['first'])<h and abs(b['last']-v['last'])<h and (two or abs(b['period']-v['period'])<h) for b in keep):continue
    if any(abs(b['period']-v['period'])<.16*h and abs(phase(v['epoch'],b['period'],b['epoch']))<h for b in keep):continue
    keep.append(v);v['rank']=len(keep)
    if len(keep)>=top:break
   picks.extend(keep)
 return picks
def search(r,inject=None,mirror=1.,rotation=True):
 segs=[];metadata=[]
 for camp,t,y,m in raw(r):
  t,y=masked(r,t,y)
  if inject is not None:
   p,e,d,depth=inject
   loss=np.mean([np.clip((.5-abs(phase(t+CAD*(j/10),p,e))/d)/.13,0.,1.)for j in range(-5,6)],axis=0)
   y=y-depth*loss
  v=prep(t,mirror*y,rotation)
  if v is None:continue
  segs.append((camp,v));metadata.append(dict(camp=camp,n=len(t),sha256=m['sha256'],sig=float(v[2]),rot=v[3]))
 return dict(epic=r.epic,control=r.control,visits=metadata,hits=scan(segs,r))
def do(i,r,root,verbose):
 p=root/f'{r.epic}.json.gz'
 if p.exists():return 'cached'
 if not all(paths(r.epic,c)[1].exists()for c in r.train):return 'unavailable'
 x=search(r)
 write(p,gzip.compress(json.dumps(x,separators=(',',':')).encode(),compresslevel=3,mtime=0))
 if verbose:
  print(i,r.epic,r.control,[(m['n'],round(m['sig']),[round(z[0],3)for z in m['rot']])for m in x['visits']],flush=True)
  for v in x['hits']:
   if v['rank']==1:print('  ',*[round(v[u],4)for u in 'sign nev period epoch duration mes drop rank_score rp flux'.split()],flush=True)
 return 'ok'
def run(a,b,verbose=0):
 st=time.monotonic();root=Path('tmp/results');root.mkdir(exist_ok=True,parents=True);code()
 cnt={}
 for i,r in enumerate(list(sample().values())[a:b],a):
  try:res=do(i,r,root,verbose)
  except Exception as e:
   import traceback
   print('ERROR',r.epic,repr(e),flush=True);traceback.print_exc(limit=3);res='error'
  cnt[res]=cnt.get(res,0)+1
  if (i-a+1)%50==0 or i==b-1:print(stamp(),i+1,round(time.monotonic()-st,2),cnt,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
