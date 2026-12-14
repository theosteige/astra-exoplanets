"""Check event morphology and aliases on the already obtained discovery light curves."""
from evidence import *
from family import stars
from pathlib import Path
def points(root,obj):
 k=obj['KIC'];j=obj['choice']
 pred=obj['prediction']
 p,e,d=pred['nominal']
 data=prepare(k,root/'derived');u=dict(P=p,E=e,d=d,sign=1)
 ev=observations(data,u);rows=[];cut=[]
 for meta,t,y,ys,sd,a,b,*_ in data:
  keep=np.ones(len(t),bool)
  for n in range(math.ceil((t[0]-e)/p),math.floor((t[-1]-e)/p)+1):
   center=e+p*n;dt=t-center;h=abs(dt)<3.5*d;inside=abs(dt)<.5*d+.5*LC
   if not h.any():continue
   base=h&~inside;tag=dict(KIC=k,q=meta['q'],n=n,t=center,channel=meta['CHANNEL'],points=int(inside.sum()))
   if base.sum()>=5 and inside.sum()>=1:
    x=dt[h]/d;outside=~inside[h]
    yp=y[h]-np.polynomial.polynomial.polyval(x,np.polynomial.polynomial.polyfit(x[outside],y[h][outside],2))
    yp/=max(mad(yp[outside]),sd*.90)
    ix=np.argmax(yp[~outside]);c=np.flatnonzero(inside)[ix]
    keep[c]=False
    tag.update(minutes=np.round(dt[h]*1440.,3).tolist(),sigma=np.round(yp,4).tolist(),cut_minutes=dt[c]*1440.,
               strongest=float(max(yp[~outside])),positive=int((yp[~outside]>0.).sum()),bright_near=float(min(yp[outside])))
   rows.append(tag)
  cut.append((meta,t[keep],y[keep],ys[keep],sd,a,b,None,None))
 before=measure(ev);after=measure(observations(cut,u))
 # Shorter-period predictions on additional event windows only, excluding the science clocks.
 # Compare against the same local-fit discovery reductions and again at the longer baseline.
 attr=[]
 for m,t,y,s,sd,a,b,*_ in data:
  ok=abs(residual(t,p,e))>2.*d+LC
  attr.append((m,t[ok],y[ok],s[ok],sd,a,b,None,None))
 aliases=[]
 for factor in ([2,3,4,5,11,22,44]if k==9718066 else [2,3,4,5]):
  for mult in (.8,1.,1.25):
   c=dict(u,P=p/factor,d=d*mult)
   for rad,deg in [(3.2,2),(4.5,2),(3.2,1)]:
    obs=observations(attr,c,wide=rad,degree=deg)
    alt=[x for x in obs if x['n']%factor and abs(residual(x['t'],p,e))>2.*d+LC]
    assert all(abs(residual(x['t'],p,e))>2.*d+LC for x in alt)
    aliases.append(dict(factor=factor,period=p/factor,hours=c['d']*24,rad=rad,degree=deg,**measure(alt)))
 # HZ edges and nominal radii across catalog stellar estimates. Duration impact
 # parameters are circular approximations with radius and limb-darkening omitted.
 host=[]
 for label,(inner,outer,T,R,M)in load(BASE/'model.json')[str(k)].items():
  depth=pred['mean'][3]
  scale=(M*(p/365.256)**2)**(1/3.)
  host.append(dict(label=label,T=T,R=R,M=M,hz_inner=inner,hz_outer=outer,hz=inner<=p<=outer,au=scale,
     nominal_irr=R**2*(T/5772.)**4/scale**2,Rp=109.076*R*np.sqrt(depth*1.e-6),duration_hours=d*24.,
     b_approx=math.sqrt(max(0.,1.-(24*d/(1.8149*R*(p/M)**(1./3.)))**2))))
 stars_g=load(BASE/'near.json')[str(k)]
 around=[]
 for v in stars_g:
  if v['sep']>30.:continue
  ratio=v['ratio']
  around.append(dict(id=v['id'],sep=v['sep'],dG=v['dG'],ratio=ratio,
    intrinsic_eclipse_G=pred['mean'][3]*1.e-6*(1.+ratio)/ratio))
 report=dict(KIC=k,choice=j,raw=before,trimmed=after,points=rows,aliases=aliases,host=host,neighbors=around)
 return report
def audit(root):
 out=[]
 for k,cases in stars():
  for u in cases:
   if u['choice']<=0:continue
   rep=points(root,u);out.append(rep)
   print(k,u['choice'],'raw, trim',[(rep[g]['events'],round(rep[g].get('nominal',0),3),round(rep[g].get('sap_z',0),3))for g in ['raw','trimmed']])
   print('aliases',[(a['factor'],round(a.get('nominal',0.),2))for a in rep['aliases']if a.get('nominal',0.)>3.5 and a['degree']==2])
   print('host',[(v['label'],v['hz'],round(v['nominal_irr'],3),round(v['Rp'],3),round(v['b_approx'],3))for v in rep['host']])
 (root/'robust.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':audit(Path(os.environ.get('SHORT_ROOT',str(BASE))))
