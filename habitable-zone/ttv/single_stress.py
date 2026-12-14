"""Stress the strongest one-clock trends, using strictly early timings.

Compare one and two trial bodies, alternative eccentricity and planetary
mass scales, and the response to the single most influential early row.
Edge-on visibility is a model extrapolation, never a timing observation.
"""
from single_fit import *
from transit_power import CAL,day,estimates
def derivatives(clock,x,seeds,fn):
 *_,delta=clock.setup(seeds)
 return np.column_stack([(fn(x+v)-fn(x-v))/(2.*u)for v,u in zip(np.diag(delta),delta)])
def epochs(clock,x):
 bodies=clock.bodies(x)
 raw=ttvfast.ttvfast([ttvfast.models.Planet(mu*M0,p,e,90.,0.,w,M)for p,mu,e,w,M,j in bodies],clock.ms,40.,bodies[0][0]/54.,1560.)['positions']
 ix=next(i for i,v in enumerate(bodies)if v[-1]==1)
 return np.array([t for i,t in zip(raw[0],raw[2])if i==ix and 1050.<t<1559.])
def predict(clock,res,seeds,q):
 x=np.array(res['x']);alltimes=epochs(clock,x)
 quarters=[int(v)for v in str(q.quarters).split(',')if v.isdigit()]
 spans=[(day(t),day(u)+1.)for i,t,u in CAL if i in quarters]
 centers=np.array([t for t in alltimes if 1090<t and any(a<t<b for a,b in spans)])
 if not len(centers):return dict(n=0)
 def target(z):
  a=epochs(clock,z);return a[np.argmin(abs(centers[:,None]-a),axis=1)]if len(a)else np.zeros_like(centers)
 J=derivatives(clock,x,seeds,clock.residual);B=derivatives(clock,x,seeds,target)
 V=np.linalg.pinv(J.T@J)
 sig=np.sqrt(np.maximum(0.,np.diag(B@V@B.T)))
 sn=estimates(clock.w,res['period'],len(centers))
 return dict(centers_days=centers.tolist(),sigma_days=sig.tolist(),rank=int(np.linalg.matrix_rank(J)),**sn)
def main():
 from singles.discovery import check,result
 a=check();b,r=result(a);assert b==(S/'discovery.csv').read_bytes()and r==load(S/'acquired.json')
 d=pd.read_csv(S/'discovery.csv');m=pd.read_csv(S/'roster.csv');obs=pd.read_csv('proposal/capacity.csv')
 z=load(S/'screen.json');p=load(S/'profiles.json')+load(S/'profiles_extra.json')
 report=[]
 for case in z:
  k=case['koi'];q=d[d.KOI.eq(k)].sort_values('N').reset_index(drop=True);w=m[m.KOI.eq(k)]
  if w.role.iloc[0]!='science':continue
  vis=obs[obs.num.eq(int(k))].iloc[0]
  pre=[u for u in p if u['koi']==k and u['mode']=='quality']
  if not pre or pre[0]['n']<9 or max(u['profile'] for u in pre[0]['profiles'])<14.:continue
  g=case['tracks']['quality'];one=choices(g,False);runs=[]
  # Fit the full clock, a broad-prior and a tight-prior case, and a version
  # without the most influential event. Keep all nonconverged trials visible.
  robust=[('nominal',q,1.,.045),('narrow',q,.6,.02),('wide',q,1.5,.08),('omit',q[q.N.ne(g['drop_min'][0])].reset_index(drop=True),1.,.045)]
  for mode,dat,mu,es in robust:
   c=Clock(dat,w,'quality',mu,es);attempts=[]
   for tag,t in one:
    f=c.fit([t],maxeval=165)
    if mode=='nominal'and f['step_error_z']<.2 and f['profile']>3:
     f['calendar']=predict(c,f,[t],vis)
    attempts.append(dict(seed_name=tag,**f))
   if mode=='nominal':
    for lab,seed in [('outside',g['outside']),('rival',g['rival'])]:
     if not seed or abs(g['primary']['P']/seed['P']-1)<.11:continue
     f=c.fit([g['primary'],seed],maxeval=125)
     attempts.append(dict(seed_name='two_'+lab,**f))
   runs.append(dict(mode=mode,count=c.obs.n,chi_null=c.null,attempts=attempts))
   print(k,mode,round(c.null,2),[(v['seed_name'],round(float(v['period']),3),round(float(v['mass']),2),round(float(v['profile']),2),v['converged'])for v in attempts],flush=True)
  report.append(dict(koi=k,removed=g['drop_min'][0],cases=runs))
  save(S/'stress.json',report)
if __name__=='__main__':main()
