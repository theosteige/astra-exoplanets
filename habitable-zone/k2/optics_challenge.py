"""Same-campaign alternatives to the single-event filter on EPIC 212563850."""
from optics_prf import *
from nearby_motion import local
from optics_fetch import read
from search import raw,STEP,templates
from scipy.signal import find_peaks
import pdc

def aperture(n=64,scale=.085,span=20.):
 d,meta=pdc.load(E,6)
 t,f,q,x,y=[d[key]for key in ['TIME','SAP_FLUX','SAP_QUALITY','POS_CORR1','POS_CORR2']]
 nos=np.arange(len(t))
 ok=np.isfinite(t+f+x+y)&(f>0)&((q&1130799)==0)
 t,f,x,y,q,nos=[np.asarray(z[ok],dtype=float)for z in (t,f,x,y,q,nos)]
 corrected,lev=local(t,f,x,y,days=.28,scale=scale,span=span,neighbors=n)
 return SimpleNamespace(t=t,f=f,q=q.astype(int),x=x,y=y,nos=nos.astype(int),corrected=corrected,lev=lev)

def event(t,f,center=T0,d=D0,degree=1,bound=4.,sig=None):
 if sig is None:sig=max(8.,mad(np.diff(f)[np.diff(t)<1.5*CAD])/math.sqrt(2.))
 if np.sum(abs(t-center)<bound*d)<12:return
 w=win(t,f,sig,center,d,degree,bound)
 if not w:return
 w.camp=6;w.j=0
 return diagnostics(w,center,1.,d,.13)

def survey(t,f,d=D0):
 keep=(abs(phase(t,INNER[1],INNER[0]))>.14)
 t=np.ascontiguousarray(t[keep]);y=np.ascontiguousarray(f[keep]);sig=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])/math.sqrt(2.))
 n=int(round((t[-1]-t[0])/STEP))+1
 _,_,z,w,cov,s=templates((t,y,sig,[]),6,t[0],n,d)
 epoch=t[0]+STEP*np.arange(n)
 live=(w>0)&(cov>.70)&(s<2.3)
 hits=[]
 for sign in [1,-1]:
  score=np.where(live,sign*z,-np.inf)
  peaks=find_peaks(score,distance=int(1.10*d/STEP))[0]
  for j in peaks[np.argsort(-score[peaks])[:8]]:
   rr=event(t,y,epoch[j],d,sig=sig)
   if rr:hits.append(dict(sign=sign,epoch=epoch[j],quick_z=score[j],quick_ppm=score[j]/w[j],signed_z=sign*rr['z'],depth=sign*rr['depth'],rms=s[j],coverage=cov[j]))
 return hits

def sources():
 obs=read(E)[6]
 for tag,(t,y)in obs.items():yield tag,t,y
 for c,t,y,q in raw(sample()[N]):
  assert c==6;yield 'neighbor_SFF',t,y
 for n,s,span in [(38,.055,8.),(64,.085,20.),(96,.14,24.),(150,.08,20.)]:
  a=aperture(n,s,span)
  yield f'SAP_{n}',a.t,a.corrected
  if n!=64:continue
  hist=[]
  for j in np.where(abs(a.t-T0)<1.1*D0)[0]:
   hist.append(dict(row_index=a.nos[j],time=a.t[j],flux=a.f[j],x=a.x[j],y=a.y[j],quality=a.q[j],corr=a.corrected[j],leverage=a.lev[j]))
  save(F/'pointing.csv',hist)
  for tag,k in [('SAP_low',a.lev<.25),('SAP_strict',(a.q==0)&(a.lev<.25)),('SAP_cut',(a.q==0)&(a.lev<.20)&(np.abs(a.x)<.78))]:
   yield tag,a.t[k],a.corrected[k]

def controls():
 a=frame();center=a.meta['positions'][0]['sky']
 rows=[]
 for e,r in sample().items():
  if 6 not in r.train:continue
  delta=(np.array([float(r.ra),float(r.dec)])-center)*[3600*np.cos(np.deg2rad(center[1])),3600]
  tx,ty=(a.origin+a.xy[0])+np.linalg.solve(a.sky,delta)
  if not (32.<tx<1091. and 38.<ty<1010.)or np.linalg.norm(delta)<300.:continue
  for c,t,y,m in raw(r):
   if c!=6:continue
   b=event(t,y)
   if b:rows.append(dict(epic=e,detx=tx,dety=ty,url=m['url'],sha256=m['sha256'],**b))
 return rows

def run():
 stats=[];search=[];known=[];grid=[]
 for label,t,y in sources():
  for deg,b in [(1,4.),(2,2.85),(2,5.)]:
   q=event(t,y,degree=deg,bound=b)
   if q:stats.append(dict(source=label,degree=deg,bound=b,**q))
  z=survey(t,y)
  search.extend(dict(source=label,**v)for v in z)
  for j in range(6):
   q=event(t,y,INNER[0]+j*INNER[1],INNER[2])
   if q:known.append(dict(q,source=label,cycle=j))
  j=np.argmin([abs(v['epoch']-T0)for v in z])
  print(label,'target',round(stats[-3]['z'],2),'top',[(round(v['epoch'],2),round(v['quick_z'],2),round(v['signed_z'],2))for v in z[:3]],'anti',round(max(v['quick_z']for v in z if v['sign']==-1),2),flush=True)
 p,meta=pdc.load(E,6)
 for t,f,x,y,q in zip(*[p[k]for k in ('TIME','SAP_FLUX','POS_CORR1','POS_CORR2','SAP_QUALITY')]):
  if not np.isfinite(t) or min(abs(t-T0),abs(t-(INNER[0]+4*INNER[1])))>.25:continue
  opt=lambda v:float(v)if np.isfinite(v)else None
  grid.append(dict(time=t,sap=opt(f),x=opt(x),y=opt(y),quality=int(q)))
 other=controls()
 print('Projected channel controls',len(other),'median z',np.median([q['z']for q in other]),flush=True)
 for name,rows in [('alternates',stats),('search',search),('known',known),('quality',grid),('detector',other)]:save(F/(name+'.csv'),rows)
if __name__=='__main__':run()
