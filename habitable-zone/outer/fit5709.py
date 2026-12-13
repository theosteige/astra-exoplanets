"""Local TESS discovery-only ephemeris for TIC 286813592. No independent test data read."""
from common import *
from scipy.linalg import cho_factor,cho_solve
from scipy.special import logsumexp,softmax
from scipy.stats import qmc
from collections import OrderedDict
import io,time
T=286813592;OUT=Path('toi5709')
E0=1900.2083333333333;P0=50.6020
INNER=(3.38102268268616,1899.969827,1.90124515/24)
PHOT=Path('observations')/str(T)
SECT={22:0,46:13,49:15}
def read(s,raw=False):
 path=PHOT/f'{s:03d}.npz';m=json.loads(path.with_suffix('.json').read_bytes())
 assert s in SECT and m['sector']==s and m['tic']==T and sha(path.read_bytes())==m['extracted_sha']
 with np.load(path) as a:t=a['t'].astype('d');f=a['raw' if raw else 'f'].astype('d')
 return t,f
def visit(s,raw=False,radius=.30,omit=True,order=1):
 n=SECT[s];ep=E0+n*P0;t,y=read(s,raw)
 u=abs(t-ep)<radius
 im=abs(phase(t,*INNER[:2]))<.90*INNER[2]
 ok=u&np.isfinite(y)&(y>0)
 print('sector',s,'epoch',ep,'time span',t.min(),t.max(),'known mid offset hr',24*(phase(ep,*INNER[:2])),'inside mask',np.sum(ok&im),flush=True)
 if omit:ok&=~im
 t=t[ok];y=1e6*(y[ok]/np.median(y[ok])-1.)
 wn=mad(np.diff(y))/np.sqrt(2.)
 dur=6./1440.
 gr=np.floor((t-t.min())/dur+1.e-4).astype(int)
 count=np.bincount(gr);g=count>0
 bx=np.bincount(gr,t-ep)[g]/count[g];by=np.bincount(gr,y)[g]/count[g]
 err=np.maximum(1450.,wn)/np.sqrt(count[g]);X=np.stack([bx**k for k in range(order+1)],axis=1)
 dx=abs(bx[None,:]-bx[:,None]);out=[]
 for amp,tauhr in [(0.,1.),(350.,.6),(350.,2.5),(700.,1.),(700.,3.),(1200.,2.5)]:
  a=np.sqrt(3.)*24.*dx/tauhr
  K=amp*amp*(1.+a)*np.exp(-a)+np.diag(err**2)
  L=cho_factor(K)
  V=cho_solve(L,np.eye(len(bx)))
  A=X.T@V@X
  Q=V-V@X@np.linalg.solve(A,X.T@V)
  l0=-.5*(by@Q@by+2*np.sum(np.log(np.diag(L[0])))+np.linalg.slogdet(A)[1])
  out.append((Q,Q@by,l0))
 return n,bx,by,out
def qtile(a,w):
 o=np.argsort(a);cum=np.cumsum(w[o]);return np.interp([.025,.16,.50,.84,.975],cum,a[o]).tolist()
def shape(x,d,i):
 # Average of three points across one six-minute bin
 return sum(np.clip((.5*d-abs(x+q))/(i*d),0,1) for q in (-2./1440.,0.,2./1440.))/3.
def likelihood(z,mat,s):
 n,bx,by,out=mat
 x=bx[None,:]-(z[:,0,None]-E0)-n*(z[:,1,None]-P0)
 d=z[:,2,None]/24.;i=z[:,3,None];dep=z[:,4,None]
 M=dep*shape(x,d,i)
 ans=[]
 for Q,v,l0 in out:
  ans.append(l0-(M@v)-.5*np.sum((M@Q)*M,axis=1))
 return logsumexp(ans,axis=0)-logsumexp([r[-1]for r in out])
def compute(tag='main',power=16,**kw):
 # A common local timing mode near the discovery period. Other aliases are separate hypotheses.
 slots={s:visit(s,**kw) for s in SECT}
 seeds=qmc.Sobol(d=5,scramble=True,seed=57091213).random_base2(power)
 e=E0+(seeds[:,0]-.5)*.102
 e2=E0+15*P0+(seeds[:,1]-.5)*.10
 p=(e2-e)/15.
 d=1.55+seeds[:,2]*2.90
 i=.055+seeds[:,3]*.245
 depth=340+seeds[:,4]*2750.
 z=np.c_[e,p,d,i,depth]
 scores=[]
 for a in range(0,len(z),2048):
  scores.append(np.array([likelihood(z[a:a+2048],mat,s)for s,mat in slots.items()]).T)
 ls=np.vstack(scores);l=np.sum(ls,axis=1)
 wt=softmax(l);ess=1./(wt@wt)
 k=np.argmax(l)
 stats=dict(label=tag,draws=len(z),ess=ess,lmax=l[k],map=z[k].tolist(),per_visit_at_max=ls[k].tolist(),cov_0_1=np.cov(z[:,:2].T,aweights=wt).tolist())
 for j,key in enumerate(['t0_btjd','period_d','duration_h','ingress_fraction','depth_ppm']):stats[key]=qtile(z[:,j],wt)
 print(tag,stats,flush=True)
 (OUT/(tag+'.json')).write_text(json.dumps(stats,indent=2))
 if tag=='main':
  ids=np.searchsorted(np.cumsum(wt),(np.arange(2048)+.5)/2048.)
  pd.DataFrame(z[ids],columns=['t0_btjd','period_d','duration_h','ingress_fraction','depth_ppm']).to_csv(OUT/'posterior.csv',index=False)
  rows=[]
  for n in range(-290,86):
   x=z[ids,0]+2457000.+n*z[ids,1]
   q=np.percentile(x,[2.5,16.,50.,84.,97.5])
   rows.append([n,*q])
  pd.DataFrame(rows,columns=['cycle','BJD_TDB_lo95','lo68','median','hi68','hi95']).to_csv(OUT/'events.csv',index=False)
if __name__=='__main__':
 for tag in sys.argv[1:]:
  if tag=='main':compute('main',17)
  if tag=='raw':compute('raw',15,raw=True)
  if tag=='short':compute('short',15,radius=.21)
  if tag=='wide':compute('wide',15,radius=.42,order=2)
  if tag=='include':compute('include',15,omit=False)
