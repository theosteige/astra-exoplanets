"""Discovery timing diagnostics. No verification-file functionality."""
from acquire import *
from types import SimpleNamespace as ns
from scipy.stats import chi2
def input_tables():
 lk=check()
 assert load('acquired.json')['discovery_sha256']==digest('discovery.csv')
 d=pd.read_csv('discovery.csv')
 assert (d.tn<1090).all() and {f'{x:.2f}'for x in d.KOI}==set(lk['allowed'])
 m=pd.read_csv('sample.csv'); a=pd.read_csv('published.csv')
 return d,m,a
def mad(x):
 if len(x)==0:return np.nan
 return 1.4826*np.median(abs(x-np.median(x)))
def obs(g,mode='core'):
 # Keep full mission flags out of the core discovery fit and diagnose separately.
 if mode=='flags':g=g[g['f_O-C'].isna()]
 k=g.N.values.astype(float);e=g['e_O-C'].values.astype(float)
 y=g['O-C'].values.astype(float);t=g.tn.values.astype(float)
 ref=np.polyfit(k,t,1)
 y=y+(t-np.polyval(ref,k))*1440.
 e=np.maximum(e,max(np.median(e)*.38,.6))
 if mode=='equal':e[:]=np.median(e)
 X=np.column_stack([k*0+1,(k-np.mean(k))/np.ptp(k)])
 if mode!='plain':
  for _ in range(4):
   b=np.linalg.lstsq(X/e[:,None],y/e,rcond=None)[0]
   z=abs(y-X@b)
   # only isolate grossly discrepant measurements relative to errors AND residual spread
   s=max(mad(y-X@b),np.median(e))
   e=np.maximum(e,z/(4.5*max(1.,s/np.median(e))))
 b=np.linalg.lstsq(X/e[:,None],y/e,rcond=None)[0]
 resid=y-X@b
 p=ref[0]+b[1]/np.ptp(k)/1440
 t0=ref[1]+(b[0]-b[1]*np.mean(k)/np.ptp(k))/1440
 return ns(k=k,t=t,y=y,e=e,x=X,r=resid,p=p,t0=t0,span=np.ptp(t),n=len(g),ko=float(g.KOI.iloc[0]),ref=ref)
def basis(o,fq,x=None):
 if x is None:x=o.x
 q=np.linalg.qr(x/o.e[:,None],mode='reduced')[0]
 ph=(2*np.pi*fq[:,None])*(o.t-550)
 a=np.cos(ph)/o.e
 b=np.sin(ph)/o.e
 a-=(a@q)@q.T;b-=(b@q)@q.T
 na=np.linalg.norm(a,axis=1)
 a/=np.maximum(na,1e-9)[:,None]
 b-=a*np.sum(a*b,axis=1)[:,None]
 nb=np.linalg.norm(b,axis=1)
 b/=np.maximum(nb,1e-9)[:,None]
 return np.stack((a,b),axis=1)
def grid(o):
 return np.arange(.42/o.span,.4998/o.p,1/(15*o.span))
def fit_fixed(o,f,x=None,mask=None):
 if x is None:x=o.x
 if mask is None:mask=np.ones(o.n,dtype=bool)
 th=2*np.pi*f*(o.t-550)
 z=np.column_stack([x,np.cos(th),np.sin(th)])
 def wls(A):
  co=np.linalg.lstsq((A/o.e[:,None])[mask],(o.y/o.e)[mask],rcond=1e-9)[0]
  r=o.y-A@co
  return co,r,np.sum((r[mask]/o.e[mask])**2)
 b,r,chi=wls(z);_,r0,base=wls(x)
 return ns(b=b,r=r,chi=chi,base=base,gain=base-chi,amp=np.linalg.norm(b[-2:]),phase=np.arctan2(b[-1],b[-2]),r0=r0,osc=z[:,-2:]@b[-2:])
def strongest(o,x=None):
 if x is None:x=o.x
 fq=grid(o)
 if len(fq)<1: return
 b=basis(o,fq,x)
 z=np.sum((b@(o.y/o.e))**2,axis=1)
 im=int(np.argmax(z));f=fq[im]
 s=fit_fixed(o,f,x)
 # An independently refitted deletion bound, fixing the discovery frequency.
 worst=min(fit_fixed(o,f,x,np.arange(o.n)!=i).gain for i in range(o.n))
 return ns(f=f,b=b,fq=fq,gain=z[im],s=s,worst=worst)
def nulls(o,h,n=512,seed=143298):
 rng=np.random.default_rng(seed+int(o.ko*100+.5));r=h.s.r0/o.e
 # Symmetric residual signs around the null, preserving time-dependent uncertainty.
 # These are exploratory, not calibrated final significance levels.
 b=h.b.reshape(-1,o.n);out=[]
 for start in range(0,n,64):
  Y=rng.choice([-1.,1.],size=(o.n,min(n-start,64)))*r[:,None]
  w=b@Y
  out.extend((w[0::2]**2+w[1::2]**2).max(axis=0))
 return (1+sum(v>=h.gain for v in out))/(n+1)
def pairs(row,m):
 out=[]
 a,b=row.koi_period,row.KOI
 for w in m[m.KOI.ne(b)].itertuples():
  p,q=sorted((a,w.koi_period))
  for z in [1,2,3]:
   for j in range(z+1,10):
    if np.gcd(j,z)!=1:continue
    off=q/p*(j-z)/j-1
    if abs(off)>.07:continue
    f=abs(j/q-(j-z)/p)
    out.append(dict(koi=w.KOI,f=f,detune=off,order=z,j=j,ratio=f'{j}/{j-z}'))
 return sorted(out,key=lambda v:(v['order'],abs(v['detune'])))
def scan():
 d,m,a=input_tables();results=[];primary={}
 for k,g in d.groupby('KOI'):
  row=m[m.KOI==k].iloc[0];ne=m[m.KIC==row.KIC]
  if len(g)<7:continue
  o=obs(g);h=strongest(o)
  if h is None:continue
  f=h.f;s=h.s
  pp=pairs(row,ne)
  e=pp[0]if pp else {}
  if pp:
   nearest=min(pp,key=lambda z:abs(z['f']-f))
   label=lambda z:'%.2f %s %.1f'%(z['koi'],z['ratio'],1/z['f'])
  p0=nulls(o,h)
  u=obs(g,'flags') if g['f_O-C'].isna().sum()>=7 else None
  gflag=fit_fixed(u,f).gain if u else np.nan
  facts=dict(KOI=k,host=row.kepler_name,KIC=row.KIC,role=row.role,n=o.n,neff=(1/o.e**2).sum()**2/(1/o.e**4).sum(),P=o.p,E=o.t0,P_in=row.P_in,P_out=row.P_out,hz=row.P_in/o.p,err=np.median(o.e),base=s.base,scale=mad(o.r),sd=mad(s.r),peak=1/f,cycles=f*o.span,gain=h.gain,frac=h.gain/max(1,s.base),amp=s.amp,phase=s.phase,minus1=h.worst,flag=gflag,null=p0,V=row.V,partner=row.KOIprt,near=label(nearest)if pp else '',nearDf=abs(nearest['f']-f)*o.span if pp else np.nan,likely=label(e) if e else '')
  results.append(facts)
 out=pd.DataFrame(results).sort_values('gain',ascending=False)
 out.to_csv('oscillations.csv',index=False,float_format='%.11g')
 keys=['KOI','host','n','P','hz','err','peak','cycles','gain','frac','amp','minus1','flag','null','near']
 for role in ['calibration','science']:
  v=out[out.role.eq(role)]
  print(role,len(v),sum(v.null<.02),sum(v.gain>25))
  print(v.head(23)[keys].round(3).to_string(index=False))
if __name__=='__main__':scan()
