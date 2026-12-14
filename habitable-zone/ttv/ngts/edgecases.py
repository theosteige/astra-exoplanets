"""Measure unseeded partial coverage and a range of durations for the two selected clocks."""
from stress import *
def extended(t,f,s,P,E,h,order):
 d=h/24.;events=[]
 for j in range(int(np.floor((t.min()-E)/P)),int(np.ceil((t.max()-E)/P))+1):
  e=E+j*P;use=abs(t-e)<min(4./24.,3.*d)
  x=(t[use]-e)/d;y=-f[use];sig=s[use]
  core=sum(abs(x)<.35);L=sum(x<-.55);R=sum(x>.55)
  if core<2:continue
  if L+R<9 or max(L,R)<5:continue
  shape=sum(center_shape(x+du*STEP/d)for du in (-.4,-.2,0,.2,.4))/5.
  X=np.column_stack([x**l for l in range(order+1)]+[shape])
  w=1/np.maximum(sig,.55*np.median(sig))**2
  try:
   for m in range(2):
    cov=np.linalg.inv(X.T@(X*w[:,None]));beta=cov@(X.T@(w*y))
    fit=X@beta;u=(y-fit)*np.sqrt(w)
    if not m:w*=np.minimum(1.,4./np.maximum(abs(u),1.e-6))
   err=np.sqrt(cov[-1,-1]*max(1.,(u@u)/(len(u)-order-2)))
   if not err>0:continue
   events.append(dict(k=j,e=e,core=int(core),left=int(L),right=int(R),depth=float(beta[-1]),err=float(err),z=float(beta[-1]/err)))
  except np.linalg.LinAlgError:continue
 return events
def aggregate(rows,scale):
 w=1./np.array([v['err']for v in rows],float)/scale
 z=np.array([v['depth']for v in rows],float)*w
 return metric(z,w)
def coverage(paths,index):
 st=table(D/'roster.csv')[index-1];t,f,s=data_for(st,paths)
 pairs=next(v for v in load(D/'consensus.json')if v['index']==index)
 a=next(v for v in pairs['checks']if v['segment']=='dip'and v['search']=='dealiased'and abs(v['r']['P']-({11:6.723807297,8:4.731135911}[index]))<1e-6)
 P,E,h=[a['r'][k]for k in ('P','E','D')]
 known=[round((v[0]-E)/P)for v in a['r']['events']]
 data=[]
 for ell in [.55,.78,1.08,1.5]:
  b=mapping(t,f,s,ell)[3]
  for order in (0,1,2):
   y=extended(t,f,s,P,E,ell,order)
   extra=[v for v in y if v['k']not in known];dr=[v for v in y if v['k']in known]
   u=aggregate(y,b);z=aggregate(extra,b);d=aggregate(dr,b)
   rr=109.076*float(st['rad'])*np.sqrt(max(u['depth']or 0,0.)*1.e-6)
   tension=((z['depth']-d['depth'])/np.hypot(z['error'],d['error']))if z['n']and d['n']else None
   data.append(dict(h=ell,degree=order,stat=u,added=z,original=d,radius=rr,tension=tension,events=y,inflation=b))
   if ell==h or order==1:print(index,ell,order,u['n'],round(u['z']or 0,2),round(rr,3),z['n'],round(z['z']or 0,2),round(tension or 0.,2),flush=True)
 return dict(index=index,key=st['key'],P=P,E=E,D=h,known=known,observed=a['core_sampled'],fits=data)
def run(paths):
 return [coverage(paths,i)for i in (11,8)]
if __name__=='__main__':
 access();rows=run(source_sets(D));out=D/'edges.json'
 if out.exists():assert load(out)==rows
 else:record(out,rows)
