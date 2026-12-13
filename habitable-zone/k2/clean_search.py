"""Signed second scan of discovery data after screening simultaneous excursions and refining stellar priors."""
from search import *
from rank_k2 import priors,stellar,bounds
from ensemble import table
import copy, math
from collections import Counter
def clean(r,c,t,y,table=table):
 ref=table(c)
 if ref is None:return t,y,0
 i=np.searchsorted(ref[:,0],t-.5*CAD).clip(0,len(ref)-1)
 m=abs(ref[i,0]-t)<.45*CAD
 a=ref[i]
 # A fixed, sign-invariant mask based on reference stars, successful on the
 # three false 25.50-day peaks previously found across campaign 5.
 N=float(np.median(a[:,1]))
 k=math.sqrt(600./max(N,45.))
 cut=m&((abs(a[:,2])>.45*max(1,k*.56))|(a[:,3]>1.53*max(1,k*.42))|
        (np.maximum(a[:,4],a[:,5])>max(.055,.035*k))|(np.maximum(a[:,6],a[:,7])>max(.028,.017*k)))
 # Suppress a lone impulse which has no same-sign support from either adjacent sample.
 links=(np.diff(t)<1.5*CAD)
 if links.sum()<100:return t[~cut],y[~cut],int(cut.sum())
 sd=max(mad(np.diff(y)[links])/np.sqrt(2),8.)
 z=(y[1:-1]-.5*(y[:-2]+y[2:]))/sd
 cut[1:-1]|=(links[1:]&links[:-1]&(abs(z)>6.2)&(abs(y[2:]-y[:-2])<.70*abs(z)*sd))
 return t[~cut],y[~cut],int(cut.sum())
def update(r,st):
 pri=priors(r,st.get(r.epic));q=copy.copy(r)
 if r.control:return q,pri
 if pri['stellar']in ('TIC','triage_MK'):
  q.r=pri['radius'];q.mass=pri['m'];q.t=pri['teff'];q.lum=pri['L']
 if not (.08<q.r<.72 and .07<q.mass<.85 and 2450<q.t<4590 and 0<q.lum<.23):return None,pri
 q.prv,q.prg,q.pmg,q.pem=[365.256*(q.lum/z)**.75/q.mass**.5 for z in bounds(q.t)]
 q.dur_h=1.815*q.r*(q.prg/q.mass)**(1/3)
 q.pmin=max(1.9,.81*q.prv);q.pmax=min(q.pem*1.18,150. if len(q.train)>1 else 76.)
 if q.pmin>=q.pmax:return None,pri
 return q,pri
def scan_clean(r,st,ns=42,top=12,inject=None,mirror=1.):
 q,pri=update(r,st)
 if not q:return None
 segs=[];meta=[]
 for camp,t,y,h in raw(r):
  t,y=masked(r,t,y)
  if inject is not None:
   p,e,d,depth=inject
   from joint import shape
   y=y-depth*shape(phase(t,p,e),d,.13)
  t,y,ncut=clean(r,camp,t,y*mirror)
  if len(t)<250:continue
  b=prep(t,y)
  if not b:continue
  segs.append((camp,b));meta.append(dict(camp=camp,n=len(t),removed=ncut,sig=b[2],rot=b[3],sha256=h['sha256']))
 return dict(epic=r.epic,control=r.control,visits=meta,stellar=pri,hits=scan(segs,q,ns=ns,top=top))
def run(lo,hi,ns=42):
 st=stellar();d=Path('tmp/clean');d.mkdir(exist_ok=True);start=time.monotonic();cnt=Counter()
 for i,r in enumerate(list(sample().values())[lo:hi],lo):
  p=d/f'{r.epic}.json.gz'
  if p.exists():cnt['cached']+=1;continue
  try:
   v=scan_clean(r,st,ns)
   if not v:cnt['stellar']+=1;continue
   write(p,gzip.compress(json.dumps(v,separators=(',',':')).encode(),compresslevel=3,mtime=0))
   cnt['processed']+=1
  except Exception as err:
   print('error',r.epic,repr(err),flush=True);cnt['error']+=1
  if i<12 or (i+1)%50==0 or i+1==hi:print(stamp(),i+1,round(time.monotonic()-start,2),dict(cnt),flush=True)
 print(stamp(),'end',lo,hi,dict(cnt),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
