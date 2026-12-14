"""Post-selection diagnostics of the 30.358 d template. Read only approved Kepler-560 discovery hashes."""
from evidence import *
from design import save
from astropy.timeseries import LombScargle
from scipy.ndimage import median_filter
def case():
 k=8845205;v=load(BASE/'scan/8845205.json');z=load(BASE/'derived/8845205.json')
 u=v['offset_dip'][8]
 assert v['allocation']==H==z['allocation']and v['arrays']==z['array_sha256']and abs(u['P']-30.35781834)<1.e-7
 r=allocation()[0][k]
 assert set(m['q']for m in z['sources'])==set(map(int,r['train'].split()))and not set(r['train'].split())&set(r['test'].split())
 assert {q['role']for q in rows(BASE/'roles.csv.gz')if int(q['KIC'])==k and q['seen_sha']}=={'train'}
 return k,r,u
def activity(rows0,u):
 out=[];summary={}
 for channel in [2,3]:
  tab=[]
  for m,t,*values in rows0:
   y=values[channel-2];x=(t-t.mean())/np.ptp(t)
   dev=y-np.polyval(np.polyfit(x,y,2),x)
   ok=abs(dev-np.median(dev))<4.5*mad(dev)
   codes=np.floor(8*t).astype(int);codes0,idx=np.unique(codes[ok],return_inverse=True)
   w=np.bincount(idx);tab.extend(zip(np.bincount(idx,weights=t[ok])/w,np.bincount(idx,weights=dev[ok])/w))
  x,y=np.asarray(tab).T
  ls=LombScargle(x,y)
  f=np.arange(1./85.,1./.36,1./(10.*np.ptp(x)))
  s=ls.power(f,method='fast');ord0=np.argsort(-s)
  peaks=[];px=[]
  for j in ord0:
   if not peaks or min(abs(f[j]-v)for v in px)>3./np.ptp(x):
    px.append(float(f[j]));peaks.append(dict(period=1./f[j],power=s[j],amplitude=float(np.hypot(*ls.model_parameters(f[j])[-2:]))))
    if len(peaks)>=12:break
  queries=[]
  p=u['P'];f0=1./p;fin=1./u['inner'];fm=abs(3.*fin-5.*f0)
  for a in sorted(set([f0,fin,abs(fin-f0),fin+f0,f0+fm,f0-fm,f0+1./372.53,f0-1./372.53]+[j*f0 for j in (2.,3.,.5,4.,5.,6.,7.)])):
   queries.append(dict(period=1./a,power=float(ls.power(a)),amplitude=float(np.hypot(*ls.model_parameters(a)[-2:])),peak_power_within_one_bin=float(max(s[abs(f-a)<1./np.ptp(x)]))))
  summary['PDC'if channel==2 else'SAP']=dict(bin_days=.125,smooth='quadratic per quarter',points=len(x),peaks=peaks,queries=queries)
  print('Rotation peaks',channel,*[(round(v['period'],4),round(float(v['power']),5))for v in peaks[:5]],flush=True)
 return summary
def diagnostics():
 k,r,u=case()
 p,e,d=map(u.get,['P','E','d'])
 D=prepare(k,BASE/'derived')
 out=[];notes={}
 def add(label,data,clock=u,**kw):
  ev=observations(data,clock,**kw);s=measure(ev)
  if len(ev)>1:
   out.append(dict(label=label,P=clock['P'],E=clock['E'],h=24*clock['d'],A=clock['A'],B=clock['B'],**s))
   print(label,len(ev),*[round(s[j],3)for j in ['nominal','sap_z','mean','uncertainty','loo','loq']],flush=True)
  return ev
 primary=add('primary',D)
 pb,eb,win=mask(k)[0]
 notes['phase']=[dict(n=z['n'],q=z['q'],offset_minutes=(z['t']-e-z['n']*p)*1440.,nearest_b_hours=residual(z['t'],pb,eb)*24.,depth=z['depth'],error=z['error'])for z in primary]
 notes['quarter_omissions']={}
 for q in sorted(set(z['q']for z in primary)):
  notes['quarter_omissions'][q]=measure([z for z in primary if z['q']!=q])
 for hours in (12.,24.,48.,72.):
  add('anchor mask '+str(hours),prepare(k,BASE/'derived',extra=[(pb,eb,hours/24.)]))
 for ratio in (2.,3.,4.,5.):
  t=prepare(k,BASE/'derived');all0=[]
  for j in range(1,int(ratio)):
   v=dict(u,E=e+j*p/ratio);all0+=observations(t,v)
  notes['extra_'+str(int(ratio))]=measure(all0)
  print('Independent cycles P/'+str(int(ratio)),len(all0),round(notes['extra_'+str(int(ratio))].get('nominal',0.),2))
 for hh in (1.95,2.45,2.75,3.11,3.5,3.85,4.2,4.7,5.4,6.4):
  add('duration '+str(hh),D,dict(u,d=hh/24.))
 for scale in (-1.,-.5,0.,.25,.5,.75,.875,1.125,1.25,1.5):
  add('scale '+str(scale),D,dict(u,A=scale*u['A'],B=scale*u['B']))
 for w in (6,12,24):
  flagged=[];bad=[]
  for z,t,y,s,sd,*rest in D:
   q=y-median_filter(y,53,mode='nearest')
   hot=(q< -5.*sd)
   gap=t[1:][np.diff(t)>2.*LC]
   avoid=np.r_[t[hot],gap,t[0],t[-1]]
   idx=np.searchsorted(np.sort(avoid),t)
   dd=np.abs(np.sort(avoid)[np.minimum(idx,len(avoid)-1)]-t)
   dd=np.minimum(dd,np.abs(np.sort(avoid)[np.maximum(idx-1,0)]-t))
   good=dd>w/24.
   if good.sum()>60 and np.sum(np.diff(t[good])<1.1*LC)>30:flagged.append((z,t[good],y[good],s[good],sd,*rest))
   bad.extend(t[hot].tolist())
  f_events=add('avoid gap or flare '+str(w),flagged)
  notes['flare_mask_'+str(w)]=dict(surviving_events=len(f_events),surviving_quarters=len(flagged),rejected_flares_and_noise=len(bad))
 notes['activity']=activity(D,u)
 save(BASE/'phase560.csv',out)
 (BASE/'phase560.json').write_text(json.dumps(notes,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':diagnostics()
