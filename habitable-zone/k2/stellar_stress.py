"""Rotation and flare challenges for the five-event EPIC 212609826 discovery clock.
Each harmonic fit omits the candidate windows. Only C6 data enter.
"""
from followup_clean import input_data
from scan_pdc import measure
from joint import *
from depth_stress import save,DEST
from scipy.optimize import minimize_scalar
from scipy.ndimage import median_filter
E=212609826
PATH=Path(f'findings/secondary/{E}')
def trial():
 return next(r['trial']for r in json.loads((DEST/'trials.json').read_text()) if r['epic']==E and r['trial']['sign']==1)
def design(t,c,p,h):
 a=(2.*np.pi/p)*(t-c)[:,None]*np.arange(1,h+1)
 return np.column_stack([np.ones(len(t)),t-c,np.sin(a),np.cos(a)])
def rotate(t,y,v):
 # Locally center and symmetrically clip before measuring the rotation frequency.
 ignore=abs(phase(t,v['period'],v['first']))<.12
 b=y-median_filter(y,size=65,mode='nearest')
 s=mad(b);k=~ignore&(abs(b)<4.5*s)
 x=t[k];z=np.clip(b[k],-3.*s,3.*s)
 def obj(pr):
  A=design(x,np.median(x),pr,3)
  a=np.linalg.lstsq(A,z,rcond=None)[0]
  return np.mean((z-A@a)**2)
 p=minimize_scalar(obj,bounds=(.4427,.4442),method='bounded',options=dict(xatol=2.e-9)).x
 return p
def predict(t,y,want,c,p,h,radius,omit):
 use=(abs(t-c)<radius)&~omit
 tx=t[use];z=y[use]
 if len(z)<15+2*h:raise ValueError('short series')
 A=design(tx,c,p,h);B=design(want,c,p,h)
 wt=(1.-((tx-c)/radius)**2)**2
 omega=wt.copy()
 for _ in range(4):
  prior=omega[:,None]*A
  a=np.linalg.solve(A.T@prior,prior.T@z)
  diff=z-A@a;sd=max(mad(diff),70.)
  omega=wt/(1.+(diff/(3.5*sd))**4)
 return B@a,sd
def view(t,y,v,p,h,radius):
 e,q=v['first'],v['period'];omit=abs(phase(t,q,e))<.16
 residual=y.copy();on=np.zeros_like(t,dtype=bool);scales=[]
 for j in range(5):
  c=e+j*q;keep=abs(t-c)<.425
  b,s=predict(t,y,t[keep],c,p,h,radius,omit)
  residual[keep]=y[keep]-b;scales.append(s);on|=keep
 return residual,np.median(scales)
def effects(t,y,v,sig,kind):
 rows=[];detail=[];p=rotate(t,y,v);c=2*v['period']/p
 print(kind,'rotation',round(p,8),'cycles',round(c,5),'2P-81Prot hr',round(24*(2*v['period']-81*p),4),flush=True)
 for h,radius in [(0,0),(2,3.),(5,3.),(6,7.),(9,8.)]:
  if h:z,sd=view(t,y,v,p,h,radius)
  else:z=y;sd=sig
  for degree,bound in [(1,2.85),(2,2.85),(2,4.9)]:
   for clip in [False,True]:
    use=np.ones_like(t,dtype=bool)
    if clip:
     # Remove only positive outliers above 3.5 sigma with respect to the
     # independent, event-excluded rotation prediction. Keep the negative tail.
     if not h:continue
     use=z<3.5*sd
    x,ev=measure([(6,t[use],z[use],max(sd,sig))],v,degree,bound)
    if not x:continue
    rec=dict(series=kind,period=p,cycle_count=c,harmonics=h,radius=radius,baseline=degree,bound=bound,reject_rises=clip,noise=max(sd,sig),
             events=len(ev),depth=x['depth'],z=x['z'],drop=x['drop'],scatter=x['chi'],worst=x['worst'])
    rows.append(rec)
    if h in (0,5,9)and bound==2.85 and degree==2:
     print(h,'clip',clip,'depth',round(x['depth']),'z',round(x['z'],2),[round(a['z'],2)for a in ev],flush=True)
     if h==5 and clip:
      for a in ev:detail.append(dict(series=kind,**a))
  if h==5:
   ee=v['first'];q=v['period']
   for j in range(5):
    k=np.where(abs(t-ee-q*j)<.10)[0]
    ids=[(round((t[i]-ee-q*j)*24.,2),round(y[i]),round(z[i]),round(z[i]/sd,2))for i in k]
    print('window',kind,j,ids,flush=True)
 return rows,detail
def run():
 v=trial();a=[];events=[]
 for tag,c,t,y,q in input_data(E):
  assert c==6
  sig=mad(np.diff(y)[np.diff(t)<1.5*CAD])*.707106781
  rows,detail=effects(t,y,v,sig,tag);a.extend(rows);events.extend(detail)
 save(PATH/'rotation_stress.csv',a);save(PATH/'events_rotation_flares.csv',events)
if __name__=='__main__':run()
