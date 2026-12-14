"""Exploratory sign-symmetric challenge to the discovery shortlist, prior to any hold."""
from evidence import *
from collections import Counter
import promote
from design import save
def reduced(data,u):
 p=u['P'];e=u['E'];d=u['d'];sg=u['sign']
 cut=[];tests=[]
 for z,t,y,s,sd,*etc in data:
  h=np.ones(len(t),bool)
  for n in range(math.ceil((t[0]-e)/p),math.floor((t[-1]-e)/p)+1):
   off=t-(e+n*p);a=np.abs(off)<max(3.6*d,7*LC);inside=abs(off)<.5*(d+LC)
   if not inside.any() or sum(a&~inside)<6:continue
   base=a&~inside
   poly=np.polynomial.polynomial.polyfit(off[base]/d,y[base],2)
   r=(y-np.polynomial.polynomial.polyval(off/d,poly))*sg
   err=max(mad(r[base]),.95*sd)
   ix=np.flatnonzero(inside)[np.argmax(r[inside])];h[ix]=False
   tests.append(dict(n=n,q=z['q'],t=e+n*p,points=int(inside.sum()),strong=float(r[ix]/err),pos=float(np.mean(r[inside]>0)),share=float(max(r[ix],0.)/max(1.,np.sum(np.maximum(r[inside],0.)))),side=float(max(abs(r[base])/err))))
  cut.append((z,t[h],y[h],s[h],sd,*etc))
 return cut,tests
def fit(k,data,u,c,stars):
 p,e,d,sg=[u[q]for q in ('P','E','d','sign')]
 x=observations(data,u);a=measure(x)
 if a.get('events',0)<2:return dict(KIC=k,label=c,events=len(x),gate=False)
 alt=[measure(observations(data,u,wide=w,degree=deg))for w,deg in [(2.65,1),(3.2,2),(4.2,2),(5.15,2),(4.2,3)]]
 cut,cen=reduced(data,u)
 reduced_fit=measure(observations(cut,u))
 f=lambda label:np.array([v.get(label,0.)for v in alt])
 sq,ss,rel=[float(np.median(f(b)))for b in ('safe_z','sap_z','loo')]
 rz=float(reduced_fit.get('nominal',0.));rs=float(reduced_fit.get('sap_z',0.))
 chop=min(sq,ss);num=int(a['events'])
 depth=a['mean'];m=stars[str(k)];r0=a['mean']*1.e-6
 fits=[(v[0]<=p<=v[1],109.076*v[3]*np.sqrt(max(0.,r0)),24.*d/(1.815*v[3]*(p/v[4])**(1./3.)))for v in m.values()]
 credible=int(sum(t and r<=2.50 and .36<w<=1.25 for t,r,w in fits))
 # A challenge chosen on discovery, never a p-value. Demand unambiguous models,
 # useful values on multiple baselines, and signal after deleting one point per event.
 gate=bool(credible>=2 and u['z']>=6.1 and u['loo']>=3.68 and chop>=5.1 and
           sq>=5.55 and rz>=4.25 and rs>=3.15 and rel>=3.5 and min(f('nominal')[1:])>=4.55)
 rank=float(.31*min(u['z'],8.5)+.13*u['loo']+.21*sq+.12*min(ss,sq+1.5)+.11*min(rz,rs)+.12*rel)
 return dict(KIC=k,label=c,events=num,n_q=a['quarters'],n_seasons=len({v['q']%4 for v in x}),P=p,hours=d*24,pp=depth,z=u['z'],leave_z=u['loo'],area=sq,sap=ss,drop=rel,starless_z=rz,starless_sap=rs,rank=rank,credible=credible,gate=gate,models=fits,refit=x,stability=alt,cadence=cen)
def main(root):
 choices=promote.screen(root)
 stars=load(BASE/'model.json');refs=rows(BASE/'controls.csv')
 groups=Counter(v['KIC']for v in choices);out=[];ctrl=[]
 for k in groups:
  data=prepare(k,root/'derived');state=load(root/f'scan/{k}.json')
  for v in choices:
   if k!=v['KIC']:continue
   c=v['trial'];u=state['dip'if c>0 else 'bright'][abs(c)-1]
   out.append(fit(k,data,u,c,stars))
 for v in refs:
  k=int(v['kepid']);data=prepare(k,root/'derived',unmask=v['kepler_name'])
  s=load(root/f"cal_scan/{v['kepoi_name']}.json")
  if s['rank_dip']is None:continue
  c=s['rank_dip'];u=s['dip'][c-1]
  ctrl.append(fit(k,data,u,c,stars))
 bundle=dict(allocation=H,shortlist=digest(root/'shortlist.json'),cases=out,controls=ctrl)
 (root/'challenge.json.gz').write_bytes(gzip.compress((json.dumps(bundle,allow_nan=False)+'\n').encode(),mtime=0))
 keys='KIC label events n_seasons P hours z leave_z area sap drop starless_z starless_sap rank credible gate'.split()
 table=[{key:v.get(key)for key in keys}for v in out]
 save(root/'challenge.csv',table)
 print('controls',[(r['KIC'],r['label'],*[round(r.get(key,0.),2)for key in ['z','leave_z','area','sap','starless_z']])for r in ctrl])
 print('gates',Counter((v['label']>0,v['gate'])for v in out))
 for v in sorted([r for r in out if r['gate']],key=lambda e:-e['rank']):
  print(*[round(v[q],3)for q in keys[:-1]])
if __name__=='__main__':main(Path(os.environ.get('ELONGATED_ROOT',str(BASE))))
