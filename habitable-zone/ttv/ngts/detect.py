"""Exploratory NGTS-only search by local signed events and coherent nights."""
from retrieve import *
from scipy.signal import find_peaks
import ctypes as ct,subprocess
STEP=1/480.
DUR=(.55,.78,1.08,1.5,2.1,2.9,4.1)
def shared():
 c=D/'windows.c';so=D/'windows.so'
 if not so.is_file()or so.stat().st_mtime<c.stat().st_mtime:
  subprocess.run(['cc','-O3','-ffp-contract=off','-shared','-fPIC',str(c),'-lm','-o',str(so)],check=True)
 a=ct.CDLL(str(so));x=ct.c_void_p;i=ct.c_int;d=ct.c_double
 for fn,ty in [(a.windows,[x,x,x,i,i,d,d,x,x]),(a.scan,[x,x,i,x,i,i,d,d,d,i,i,x,x]),(a.refine,[x,x,i,i,d,d,d,i,x,i])]:
  fn.argtypes=ty;fn.restype=None
 return a
lib=shared()
def read(star,base):
 meta=verify_unit(star,base)
 with np.load(base/(star['key']+'.npz'),allow_pickle=False)as ff:t,f,s=[ff[a].astype('d')for a in 'tfs']
 assert np.all(s>0)and np.all(np.isfinite(s))and np.all(np.isfinite(f))
 return meta,t,f,s
def extent(star,span,h):
 if star['role']=='control':return 1.10,min(95.,span*.995)
 mass,R,V,M=[float(star[k])for k in ('mass','rad','p_venus','p_mars')]
 return max(1.05,.8*V,mass*(h/(1.45*1.8149*R))**3),min(1.22*M,span*.995)
def mapping(t,f,s,h,window=2.1):
 org=np.floor(t.min()/STEP)*STEP-STEP
 g=np.ascontiguousarray((t-org)/STEP,'d');n=int(np.ceil(g.max()))+3
 y=np.ascontiguousarray(-f,'d');w=np.ascontiguousarray(1./np.maximum(s,.55*np.median(s))**2,'d')
 z=np.zeros(n);v=np.zeros(n)
 lib.windows(g.ctypes.data,y.ctypes.data,w.ctypes.data,len(g),n,h*20,window,z.ctypes.data,v.ctypes.data)
 sample=z[v>0.]
 if not len(sample):return org,z,v,1.
 factor=float(max(1.,1.4826022*np.median(abs(sample-np.median(sample))),np.quantile(abs(sample),.80)/1.28155157))
 z/=factor;v/=factor
 return org,z,v,factor
def prune(a,width,n,count):
 a=a[a[:,0]>0]
 if not len(a):return a
 a=a[np.argsort(-a[:,0],kind='stable')];keep=[]
 for j,row in enumerate(a):
  p=row[1];e=row[2]+round((n*.5-row[2])/p)*p
  if any(abs(pp-p)<.48*width*p/n and abs(e-ee-round((e-ee)/p)*p)<.5*width for pp,ee in keep):continue
  a[len(keep)]=row;keep.append((float(p),float(e)))
  if len(keep)>=count:break
 return np.ascontiguousarray(a[:len(keep)])
def seek(z,w,h,sg,limits):
 n=len(z);wid=h*20;low,high=np.asarray(limits)/STEP
 if low>=high or np.sum(w>0)<10:return [[],[]]
 hits=find_peaks(z*sg,height=1.25,distance=max(2,.7*wid))[0]
 peak=np.ascontiguousarray(hits[np.argsort(-sg*z[hits],kind='stable')],'i4')
 total=min(550,len(peak));first=min(160,total);nb=75
 if total<2:return [[],[]]
 blocks=[np.zeros((first*nb,11))for _ in range(2)]
 lib.scan(z.ctypes.data,w.ctypes.data,n,peak.ctypes.data,first,total,low,high,max(.04*n,min(low,.10*n)),sg,nb,*[b.ctypes.data for b in blocks])
 out=[]
 for pair,a in enumerate(blocks):
  b=prune(a,wid,n,32 if pair else 96)
  lib.refine(z.ctypes.data,w.ctypes.data,n,len(b),low,high,wid,sg,b.ctypes.data,pair)
  out.append(prune(b,wid,n,12 if pair else 40))
 return out
def fold(p,e,z,w,sg):
 # Reproduce the kernel's recurrence, including half-sample tie breaking.
 a=e-np.floor(e/p)*p;inds=[]
 while a<len(z)-.5:
  j=int(a+.5)
  if j>=0 and w[j]>0:inds.append(j)
  a+=p
 j=np.asarray(inds,int)
 return j,sg*z[j],w[j]
def list_out(rows,profiles,star,sg,count):
 out=[];anchors=[]
 for rank,h,a in sorted(rows,key=lambda x:-x[0]):
  org,z,w,_=profiles[h];n=len(z)
  rank,p,e,agg,loo,num,keep,raw,dep,sig,b2=map(float,a)
  mid=e+round((n*.5-e)/p)*p;wid=h*20
  if any(abs(pp-p)<.58*max(wid,u)*p/n and abs(mid-ee-round((mid-ee)/p)*p)<.58*max(wid,u) for pp,ee,u in anchors):continue
  j,zz,ww=fold(p,e,z,w,sg)
  assert len(j)==num and abs(np.dot(zz,ww)/np.linalg.norm(ww)-raw)<1.e-6,(len(j),num,raw,np.dot(zz,ww)/np.linalg.norm(ww),p,e,sg,h)
  anchors.append((p,mid,wid))
  period=p*STEP;R=float(star['rad'])
  recent=star['role']=='science'and float(star['p_venus'])<=period<=float(star['p_mars'])
  out.append(dict(rank=rank,P=period,E=mid*STEP+org,D=h,z=agg,remove_one=loo,n=int(num),supported=int(keep),raw=raw,ppm=dep,error=sig,second=b2,HZ=recent,Rp=float(109.076*R*np.sqrt(max(0,dep*1.e-6))),events=np.round(np.c_[j*STEP+org,zz,1./ww],6).tolist()))
  if len(out)>=count:break
 return out
def detect(star,t,f,s):
 vals={k:[]for k in ['dip','bright','dip_pair','bright_pair']};profiles={};stat=[]
 for h in DUR:
  lim=extent(star,np.ptp(t),h)
  if lim[0]>=lim[1]:continue
  org,z,w,a=profiles[h]=mapping(t,f,s,h)
  stat.append(dict(D=h,scale=a,n=int(np.sum(w>0)),median_err=float(np.median(1./w[w>0]))if(w>0).any()else None,limits=lim))
  for sg,key in [(1,'dip'),(-1,'bright')]:
   for l,seq in enumerate(seek(z,w,h,sg,lim)):
    vals[key+('_pair'if l else '')].extend((r[0],h,r)for r in seq)
 data={k:list_out(a,profiles,star,-1 if k.startswith('bright')else 1,8 if 'pair'in k else 24)for k,a in vals.items()}
 return dict(stats=stat,**data)
def result(star,base):
 meta,t,f,s=read(star,base)
 return dict(key=star['key'],index=int(star['index']),tic=star['tic'],star=meta['input_sha256'],array=meta['array_sha256'],**detect(star,t,f,s))
def main():
 v=argparse.ArgumentParser();v.add_argument('--start',type=int,default=1);v.add_argument('--end',type=int,default=187)
 v.add_argument('--dest',type=Path,default=D/'primary');v.add_argument('--base',type=Path,default=D/'reduced');v.add_argument('--compare',action='store_true')
 a=v.parse_args();assert __debug__ and verify()==H and 1<=a.start<=a.end<=187
 a.dest.mkdir(exist_ok=True,parents=True)
 for star in table(D/'roster.csv')[a.start-1:a.end]:
  t0=time.monotonic();file=star['key']+'.json';q=a.dest/file
  if not(a.base/file).exists():continue
  if not a.compare and q.exists():continue
  r=result(star,a.base)
  if a.compare:assert r==load(q),file
  else:record(q,r)
  def best(k):return '/'.join(f"{r[k][0][col]:.3f}"for col in ('rank','P','Rp'))if r[k]else '-'
  print(star['index'],star['host']or star['key'],(best('dip')),best('bright'),best('dip_pair'),round(time.monotonic()-t0,2),flush=True)
if __name__=='__main__':main()
