"""Discovery only. Search equally for negative and positive trains."""
from filtering import *
from discovery import allocation,load,digest,sha,H,atomic
from scipy.signal import find_peaks
import ctypes as ct
import argparse,time,sys,json,subprocess
from collections import Counter
WIDTHS=(1.18,1.68,2.42,3.48,5.,7.2,10.35,14.90)
@functools.lru_cache(None)
def built():
 path=BASE/'pairs.so'
 if not path.exists()or path.stat().st_mtime<(BASE/'pairs.c').stat().st_mtime:
  subprocess.run(['cc','-O3','-fPIC','-shared','-o',str(path),str(BASE/'pairs.c'),'-lm'],check=True)
 lib=ct.CDLL(str(path));x=ct.c_void_p;d=ct.c_double;i=ct.c_int
 lib.pairs.argtypes=[x,x,i,x,i,i,d,d,d,i,i,x];lib.pairs.restype=None
 lib.refine.argtypes=[x,x,i,i,d,d,d,i,x];lib.refine.restype=None
 return lib
def prune(raw,n,span,wid,scale=.45):
 # Suppress only trials with the same period and phase. Preserve harmonics.
 rows=raw[np.argsort(-raw[:,0],kind='stable')[:max(n*10,200)]]
 rows=rows[rows[:,0]>0].copy();kept=[]
 while len(rows)>0 and len(kept)<n:
  a=rows[0];kept.append(a)
  rest=rows[1:]
  near=np.abs(rest[:,1]-a[1])<scale*wid*rest[:,1]/span
  if near.any():
   e=rest[near,2]+np.rint((span*.5-rest[near,2])/rest[near,1])*rest[near,1]
   near[near]=abs(residual(e,a[1],a[2]))<wid*scale
   rows=rest[~near]
  else:rows=rest
 return np.array(kept,dtype='d',order='C').reshape(-1,10)
def at(z,w,i0,d,sg,plo,phi,rich=False):
 lib=built();n=len(z);wid=d/STEP
 peak=find_peaks(z*sg,height=1.45,distance=max(2,int(.95*wid)))[0]
 order=peak[np.argsort(-sg*z[peak],kind='stable')]
 use=np.ascontiguousarray(order[:560 if rich else 330],dtype='i')
 npri=min(len(use),225 if rich else 105)
 if npri<2:return []
 bins=12
 best=np.zeros((npri*bins,10))
 lib.pairs(z.ctypes.data,w.ctypes.data,n,use.ctypes.data,npri,len(use),plo/STEP,phi/STEP,.15*n,sg,bins,best.ctypes.data)
 best=prune(best,125 if rich else 64,n,wid,.36)
 if not len(best):return []
 lib.refine(z.ctypes.data,w.ctypes.data,n,len(best),plo/STEP,phi/STEP,wid,sg,best.ctypes.data)
 best=prune(best,24,n,wid,.60)
 trials=[]
 for rank,per,epoch,score,loo,nev,good,raw,depth,err in best:
  p=per*STEP;e=(i0+epoch)*STEP
  e+=p*round((STEP*(i0+n*.5)-e)/p)
  trials.append(dict(sign=sg,rank=rank,P=p,E=e,d=d,z=score,loo=loo,n=int(nev),positive=int(good),raw=raw,depth=depth,error=err))
 return trials
def unique(cands,span,maxn=24):
 have=[]
 for r in sorted(cands,key=lambda w:-w['rank']):
  p=r['P'];e=r['E'];d=r['d']
  if any(abs(t['P']-p)*span/p<max(d,t['d'])*.92 and abs(residual(e,p,t['E']))<max(d,t['d'])*.8 for t in have):continue
  have.append(r)
  if len(have)>=maxn:break
 return have
def detect(r,disk=None,injection=None,aperture='pdc',extra=(),rich=False):
 k=int(r['KIC'])
 data=prepare(k,disk,injection,aperture,extra)
 if not data:raise ValueError('no discovery observations')
 lo,hi=map(float,[r['pmin'],r['pmax']])
 c0=1.8149*float(r['R'])/float(r['M'])**(1./3.)
 span=data[-1][1][-1]-data[0][1][0]
 fits={1:[],-1:[]};trace=[]
 for hours in WIDTHS:
  d=hours/24.
  low=max(lo,(hours/(1.55*c0))**3)
  high=min(hi,(hours/(.285*c0))**3)
  if low>=high:continue
  i0,z,w=maps(data,d)
  for sg in (1,-1):
   fits[sg].extend(at(z,w,i0,d,sg,low,high,rich=rich))
  trace.append(dict(hours=hours,low=low,high=high,valid=int(sum(w>0)),neg=int(sum(z< -3)),pos=int(sum(z>3))))
 a,b=[unique(fits[sg],span)for sg in (1,-1)]
 return dict(KIC=k,index=int(r['index']),span=span,nquarters=len(data),samples=sum(len(v[1])for v in data),coverage=trace,dip=a,bright=b)
def controls(r,result):
 k=int(r['KIC'])
 with (BASE/'published.csv').open()as f:row=next(v for v in csv.DictReader(f)if int(v['kepid'])==k and v['kepler_name']!='Kepler-400 c')
 p=float(row['koi_period']);e=float(row['koi_time0bk']);d=float(row['koi_duration'])/24.
 tol=max(.001,.5*d/result['span'])
 rank=None;alias=None
 for ix,x in enumerate(result['dip']):
  if abs(x['P']/p-1)<tol and abs(residual(x['E'],p,e))<d:rank=ix+1;break
  if alias is None and any(abs(x['P']/p-f)<tol*f for f in [.25,1/3,.5,2/3,1.5,2,3,4]):alias=ix+1
 return dict(name=row['kepler_name'],P=p,E=e,d=d,rank=rank,alias=alias,score=result['dip'][rank-1]['rank']if rank else None)
def run(args):
 r,_=allocation();out=args.out or BASE/'scan';out.mkdir(parents=True,exist_ok=True)
 clock=time.monotonic()
 for k,v in r.items():
  if not args.start<=int(v['index'])<=args.end:continue
  dest=out/f'{k}.json'
  if dest.exists():continue
  before=time.monotonic()
  s=detect(v,args.disk,rich=args.rich)
  if v['category']=='control':s['control']=controls(v,s)
  s.update(allocation=H,discovery_arrays=load((args.disk or BASE/'derived')/f'{k}.json')['array_sha256'],rich=args.rich)
  atomic(dest,(json.dumps(s,indent=1,allow_nan=False)+'\n').encode())
  top=lambda z:(round(z[0]['P'],6),round(z[0]['rank'],3),round(z[0]['raw'],3),z[0]['n'])if z else None
  print(v['index'],k,round(time.monotonic()-before,3),top(s['dip']),top(s['bright']),s.get('control',''),flush=True)
 print('Finished seconds',round(time.monotonic()-clock,2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--start',type=int,default=1);p.add_argument('--end',type=int,default=34)
 p.add_argument('--out',type=Path);p.add_argument('--disk',type=Path);p.add_argument('--rich',action='store_true')
 run(p.parse_args())
