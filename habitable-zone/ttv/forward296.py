"""Model-only prospective information for Kepler-296 of the initial search.

Approximate local covariance is used to rank discriminating power. A test
would require an additional explicit forecast seal. No reserve rows requested.
"""
from full296 import *
from transit_power import qid,available,estimates
def tref(s):
 pairs=[];br=[]
 for j,o in enumerate(s.clocks):
  if not o.n:continue
  n=np.arange(0,320)
  ep=np.polyval(o.ref,n)
  for k,x in zip(n,ep):
   if not 1090<=x<=1521:continue
   if not qid(11497958,float(x)):continue
   pairs.append((j,int(k),float(x),float(np.median(o.noise))))
 return pairs
def projection_model(s,x,epochs,steps=46):
 anchors={j:np.array([r[2]for r in epochs if r[0]==j])for j in [0,2,3,4]}
 a=s.events(x,steps,1535.)
 if len(x)>17:anchors[-1]=a[-1][(a[-1]>=1090)&(a[-1]<1525)]
 else:anchors[-1]=np.array([])
 def y(z):
  v=s.events(z,steps,1535.);out=[]
  for j,t in anchors.items():
   if len(t):
    r=v[j][np.argmin(abs(v[j][:,None]-t),axis=0)]
    out.extend((r-t)*1440.)
  return np.array(out)
 base=y(x)
 dd=np.array([.02]*8+[.000003]*6+[.00005]*3+[.00002,.000002,.001,.000002,.000002])[:len(x)]
 def grad(fn):
  return np.column_stack([(fn(x+D)-fn(x-D))/(2*h)for D,h in zip(np.diag(dd),dd)])
 A=grad(s.residual);B=grad(y)
 V=np.linalg.pinv(A.T@A)
 C=B@V@B.T;nn=len(epochs)
 return dict(shift=base[:nn].tolist(),cov=C[:nn,:nn].tolist(),epochs=anchors[-1].tolist(),hidden_sigma_days=(np.sqrt(np.diag(C)[nn:])/1440.).tolist(),theta_err=np.sqrt(np.diag(V)).tolist(),theta_cov=V.tolist())
def discriminate(a,b,err,mask):
 z=(np.asarray(a['shift'])-b['shift'])[mask]
 c=(np.asarray(a['cov'])+b['cov'])[mask][:,mask]
 noise=err[mask]
 return [float(np.linalg.norm(z/noise)),float(np.sqrt(z@np.linalg.solve(np.diag(noise**2)+c,z)))]
def run():
 base=load('full296.json')
 extra=load('quality.json')
 groups=[]
 for mode in ['base','quality','clean','delete11','all']:
  cases=[v for v in base if v['mode']==mode and v['loss']=='linear'and v.get('P',0)<51]
  if mode in ['quality','delete11']:cases=[v for v in extra if v['num']==1422 and v['mode']==mode]
  s=System(mode)
  epochs=tref(s);g=[]
  for v in cases:
   q=projection_model(s,np.array(v['x']),epochs)
   q['P']=float(v.get('P',0));q['M']=float(v.get('mass',0));g.append(q)
  info=[];err=np.array([e[-1]for e in epochs])
  for i,j in [(1,0),(2,0),(1,2)]:
   out=dict(a=g[i]['P'],b=g[j]['P'])
   for name,k in [('all',[0,2,3,4]),('outer',[3,4]),('e',[3]),('f',[4])]:out[name]=discriminate(g[i],g[j],err,np.array([u[0]in k for u in epochs]))
   info.append(out)
  print(mode,[(round(v['a'],2),round(v['b'],2),np.round(v['outer'],2).tolist())for v in info],'expected e/f',[sum(u[0]==k for u in epochs)for k in (3,4)],'phase sigma d',[round(float(np.median(q['hidden_sigma_days'])),2)for q in g[1:]],flush=True)
  groups.append(dict(mode=mode,measurements=epochs,cases=g,contrasts=info));save('forward296.json',groups)
if __name__=='__main__':run()
