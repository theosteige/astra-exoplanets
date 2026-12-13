"""Compare the C6 detection to ±38 translations by the measured stellar period.

These are discovery diagnostics, conditional on the selected orbital period and
duration. Their ranks do not account for the search over clocks or stars.
"""
from stellar_stress import *
from scipy.special import logsumexp

def forecast(w,v,size=1024):
 # A fixed Sobol integration in the same parameter domain as joint.fit.
 seed=E+41
 lo=np.array([-.54,-.54,np.log(.65),.06]);hi=np.array([.54,.54,np.log(1.54),.29])
 a=qmc.Sobol(4,seed=seed,scramble=True).random_base2(16)
 params=lo+(hi-lo)*a
 ls,dep,sd=evaluate(w,v['duration'],1,params)
 wt=np.exp(ls-logsumexp(ls));ess=1/np.sum(wt**2)
 r=np.random.default_rng(seed)
 i=np.searchsorted(wt.cumsum(),(np.arange(size)+r.uniform(size=size))/size)
 depth=dep[i]+r.normal(size=size)*sd[i]
 while np.any(depth<=0):
  k=depth<=0;depth[k]=dep[i][k]+r.normal(size=k.sum())*sd[i][k]
 b,u,d,g=params[i].T;D=v['duration']
 return np.stack((v['first']+D*b,v['period']+D*(u-b)/4,D*np.exp(d),g,depth),axis=1),float(ess)

def comparison(t,y,p,v,k):
 q=v['period'];e=v['first']+k*p
 sig=mad(np.diff(y)[np.diff(t)<1.5*CAD])*.707106781
 omit=(abs(phase(t,q,v['first']))<.16)|(abs(phase(t,q,e))<.16)
 windows={False:[],True:[]}
 for j in range(-1,6):
  c=e+q*j;use=abs(t-c)<.26
  if use.sum()<9:continue
  x=t[use]
  try:b,sd=predict(t,y,x,c,p,5,3.,omit)
  except ValueError:continue
  z=y[use]-b
  for flares in windows:
   keep=z<3.5*sd if flares else np.ones_like(x,dtype=bool)
   a=win(x[keep],z[keep],max(sig,sd),c,v['duration'])
   if a:
    a.j=j;a.frac=j/4.;a.camp=6;windows[flares].append(a)
 return windows
def evaluate_series(tag,t,y,v):
 p=rotate(t,y,v);rows=[];post=[];draws={}
 for k in range(-38,39):
  both=comparison(t,y,p,v,k)
  for cut,w in both.items():
   u=dict(v,first=v['first']+k*p)
   m,ev=stats(w,u)
   if not m:continue
   rows.append(dict(series=tag,k=k,rotation=p,clip=cut,n=m['n'],z=m['z'],depth=m['depth'],drop=m['drop'],chi=m['chi'],
     **{f'cycle_{j}':next((a['z']for a in ev if a['cycle']==j),'') for j in range(5)}))
   if k==0:
    assert len(w)==5
    samples,ess=forecast(w,v);draws[cut]=samples
    for name,x in zip(['first','period','duration','ingress_frac','depth','cycle55'],[*samples.T,samples[:,0]+55*samples[:,1]]):
     q=np.quantile(x,[.025,.16,.5,.84,.975])
     post.append(dict(series=tag,clip=cut,ess=ess,key=name,lower95=q[0],lower68=q[1],median=q[2],upper68=q[3],upper95=q[4],std=float(np.std(x))))
 for cut in [False,True]:
  base=[z for z in rows if z['clip']==cut and z['k']==0][0]
  comp=[z for z in rows if z['clip']==cut and z['k']!=0 and z['n']>=3]
  vals=np.array([z['z']for z in comp]);q=draws[cut]
  print(tag,'clipped',cut,'z',round(base['z'],2),'phase controls',len(vals),np.quantile(vals,[0,.5,1]).round(2),
        'medians',np.median(q,axis=0).round(6),'sd55_h',round(np.std(q[:,0]+55*q[:,1])*24.,2),flush=True)
 return rows,post
def main():
 v=trial();rows=[];post=[]
 for tag,c,t,y,_ in input_data(E):
  assert c==6
  r,m=evaluate_series(tag,t,y,v);rows+=r;post+=m
 save(PATH/'rotation_alias.csv',rows);save(PATH/'timing.csv',post)
if __name__=='__main__':main()
