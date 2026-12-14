"""Independent local detrending, cadence and observing-window stress tests on discovery only."""
from eligible import *
from controls import metric,lag,grid
def center_shape(x):
 # Integrate trapezoid across each 3-minute bin at 5 substeps outside.
 return np.minimum(1.,np.maximum(0.,(.5-np.abs(x))/.15))
def events(t,f,s,p,e,h,degree=1):
 # Refit actual sample times with a free baseline in each event. Require
 # measured out-of-transit shoulders and do not interpolate across gaps.
 d=h/24.;delta=min(4.5/24.,(2.45 if degree==1 else 2.8)*d)
 result=[]
 ks=np.arange(int(np.ceil((t.min()-e)/p)),int(np.floor((t.max()-e)/p))+1)
 for k in ks:
  mid=e+k*p;lo,hi=np.searchsorted(t,[mid-delta,mid+delta])
  if hi-lo<max(12,.85*d/STEP):continue
  x=(t[lo:hi]-mid)/d;y=-f[lo:hi]
  if sum(x<-.54)<4 or sum(x>.54)<4 or sum(abs(x)<.5)<.54*d/STEP or sum(abs(x)>.54)<.72*d/STEP:continue
  shape=sum(center_shape(x+offset*STEP/d)for offset in [-.4,-.2,0.,.2,.4])/5.
  X=np.column_stack([x**m for m in range(degree+1)]+[shape])
  w=1./np.maximum(s[lo:hi],.55*np.median(s[lo:hi]))**2
  try:
   for i in range(2):
    inv=np.linalg.inv((X.T*w)@X);coef=inv@((X.T*w)@y)
    r=(y-X@coef)*np.sqrt(w)
    if i==0:
     lim=4.*max(1.,1.482602*np.median(abs(r-np.median(r))));w*=np.minimum(1.,lim/np.maximum(abs(r),1.e-8))
   error=np.sqrt(inv[-1,-1]*max(1.,(r@r)/(len(r)-degree-2)))
   if not np.isfinite(error)or error<=0.:continue
   result.append((k,mid,coef[-1],error,min(sum(x<-.54),sum(x>.54))))
  except np.linalg.LinAlgError:continue
 return np.array(result,dtype='d').reshape(-1,5)
def basic(x,sg=1,scale=1.):
 w=1./x[:,3]/scale;z=sg*x[:,2]*w
 m=metric(z,w)
 even=x[:,0]%2==0
 if even.any() and (~even).any():
  a=metric(z[even],w[even]);b=metric(z[~even],w[~even]);m['odd_even']=(a['depth']-b['depth'])/np.hypot(a['error'],b['error'])
 else:m['odd_even']=None
 return m
DAY=1.00273790935
def prediction(P,E,org,z,w,sg=1):
 j,zz,ww=fold(P/STEP,(E-org)/STEP,z,w,sg)
 return org+j*STEP,zz,ww
def basic_grid(G,p,e,sg,mask=None):
 u,z,w=prediction(p,e,*G,sg)
 if mask is not None:
  a=abs(lag(mask[0],u-mask[1]))>mask[2];z=z[a];u=u[a];w=w[a]
 return u,z,w,metric(z,w)
def comp(x):
 return dict(n=x['n'],z=x['z'],depth=x['depth'],error=x['error'])
def phase_diagnostics(G,p,e,h,sg,other):
 t,z,w,all0=basic_grid(G,p,e,sg);d=h/24.
 if not len(t):return dict(n=0)
 anchor=t[np.argmax(z*w)]
 daily=[]
 for kind,f0 in [('solar',1.),('sidereal',DAY)]:
  # Non-transit observations at the same nominal observing phase. Include
  # no epoch within a transit width of this trial's predicted events.
  phase=t*f0
  coherence=abs(np.mean(np.exp(2j*np.pi*phase)))
  dayp=1./f0
  q=comp(basic_grid(G,dayp,anchor,sg,(p,e,d))[-1])
  nearest=round(p*f0)/f0
  trial=comp(basic_grid(G,nearest,e,sg)[-1])if nearest>0 else {}
  shifted=[]
  for j in [-2,-1,1,2]:
   freq=abs(1/p+j*f0)
   if freq<.01:continue
   s=comp(basic_grid(G,1/freq,anchor,sg)[-1]);shifted.append(dict(j=j,P=1/freq,**s))
  increments=[abs(lag(dayp,u-anchor))for u in t]
  daily.append(dict(clock=kind,concentration=float(coherence),slip_min=(p-nearest)*1440.,max_dist_hours=float(max(increments)*24.),same_hour_excluding_trial=q,rounded_clock=trial,aliases=shifted))
 alt=[]
 for order in (2,3,4,5):
  if p/order<.4:break
  z0=basic_grid(G,p/order,e,sg,(p,e,d))[-1]
  alt.append(dict(order=order,**comp(z0)))
 shifts=np.linspace(-.5,.5,164,endpoint=False)
 metrics=[]
 for dt in shifts*p:
  if abs(dt)<d:continue
  x=basic_grid(G,p,e+dt,sg)[-1]
  if x['n']>=max(2,.55*len(t)):metrics.append(x['z'])
 others=[]
 for name,v in other.items():
  u,y,c,m=basic_grid(v,p,e,sg)
  overlap=np.any(abs(u[:,None]-t)<STEP*1.52,axis=1)
  if overlap.any():
   r=metric(y[overlap],c[overlap]);others.append(dict(key=name,**comp(r)))
 return dict(n=all0['n'],daily=daily,half_phase=comp(basic_grid(G,p,e+p*.5,sg)[-1]),short_alias_extra=alt,control_phases=dict(n=len(metrics),min=float(min(metrics))if metrics else None,max=float(max(metrics))if metrics else None),same_field=others)
def evaluate(x,p,e,h,sg,other,G,scale):
 t,f,s=x
 A=events(t,f,s,p,e,h,1);B=events(t,f,s,p,e,h,2)
 u=basic(A,sg,scale);v=basic(B,sg,scale)
 obs=phase_diagnostics(G,p,e,h,sg,other)
 return dict(alt_linear=u,alt_quad=v,nightly=np.round(A,6).tolist(),schedule=obs)
def data_for(st,base):
 meta,t,f,s=read_approved(st,base);return t,f,s
def block(st,base):
 key=st['key'];path=D/('primary'if availability(st,base)=='primary'else'redetect')
 return load(path/(key+'.json'))
def selected(st,base):
 q=block(st,base)
 if st['role']=='control':
  vals=[dict(segment=k,order=1,r=q[k][0])for k in ('dip','bright')if q[k]]
  for a in table(D/'published.csv'):
   if a['SOURCE_ID']==st['key']:
    vals.append(dict(segment='catalog',order=0,r=dict(P=float(a['pl_orbper']),E=float(a['pl_tranmid'])-2457000.,D=float(a['pl_trandur']),planet=a['pl_name'])))
  return vals
 out=[]
 for sign in ('dip','bright','dip_pair','bright_pair'):
  candidates=[dict(segment=sign,order=j+1,r=v)for j,v in enumerate(q[sign])if v['HZ'] and .01<v['Rp']<=2.7]
  out.extend(candidates[:2 if 'pair' in sign else 4])
 return out
def field_score(stars,base):
 import functools
 @functools.lru_cache(maxsize=45)
 def phot(key):return data_for(bykey[key],base)
 @functools.lru_cache(maxsize=80)
 def profile(key,h):
  t,f,s=phot(key);org,z,w,scale=mapping(t,f,s,h);return (org,z,w),scale
 bykey={v['key']:v for v in stars};out=[]
 for key,st in bykey.items():
  trials=selected(st,base)
  rows=[]
  for trial in trials:
   item=trial['r'];p,e,h=[item[v]for v in 'PED']
   sg=-1 if trial['segment'].startswith('bright')else 1
   G,beta=profile(key,h)
   other={n:profile(n,h)[0] for n in bykey if n!=key}
   a=evaluate(phot(key),p,e,h,sg,other,G,beta)
   central=1.8149*float(st['rad'])*(p/float(st['mass']))**(1./3.)
   rows.append(dict(**trial,**a,central_duration=central,width_ratio=h/central))
  out.append(dict(index=int(st['index']),key=key,status=availability(st,base),checks=rows))
 profile.cache_clear();phot.cache_clear()
 return out
def run(base,subset=None):
 from collections import defaultdict
 bands=defaultdict(list)
 for st in table_rows().values():
  label=availability(st,base)
  if label not in ('primary','alternate'):continue
  if subset and int(st['index'])not in subset:continue
  bands[st['field']].append(st)
 results=[]
 for field,stars in bands.items():
  x=field_score(stars,base);results.extend(x)
  print(field,len(stars),sum(len(q['checks'])for q in x),flush=True)
 return sorted(results,key=lambda v:v['index'])
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--direct-only',action='store_true');a.add_argument('--base',type=Path,default=D)
 arg=a.parse_args();paths=source_sets(arg.base);access()
 subset={v['index']for v in paths.cross.values()if v['aligned']}if arg.direct_only else None
 x=run(paths,subset);dest=D/('check_primary.json'if arg.direct_only else'check_all.json')
 if dest.exists():assert load(dest)==x
 else:record(dest,x)
