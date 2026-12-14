"""PRF calibration at shifted training positions and aperture-centroid challenges."""
import time,sys
from prf_211904757 import *
from copy import copy
def moment(z,aperture='2.35'):
 x=z.cam.grid;r=z.ref;ap=z.cam.ap[aperture]
 # Linear combinations corresponding to total flux and first moments.
 H=np.column_stack((np.ones(len(x)),x-z.loc))*ap[:,None]
 return H@np.linalg.inv(H.T@z.C@H)@H.T
def lin(blocks,method='full'):
 A=np.zeros((3,3));b=np.zeros(3)
 for z in blocks:
  if method=='full':w=precision(z)
  elif method=='diag':w=precision(z,1.)
  else:w=moment(z,method)
  p=prediction(z,np.array([[.10,0.],[-.10,0.],[0.,.10],[0.,-.10]]))
  X=np.column_stack([z.ref,(p[0]-p[1])/.20,(p[2]-p[3])/.20])
  q=X.T@w
  A+=q@X;b+=q@z.delta
 m=np.linalg.solve(A,b);base=b[0]/A[0,0]
 # First-order score shift at the target. Normalize by the nominal depth for
 # uniform comparisons without dividing by noisy or vanishing amplitudes.
 z0=b[0]/np.sqrt(A[0,0]);diff=m[1:]/.001
 return dict(estimate=base*1.e6,z=z0,delta_chisq=b@m-b[0]*base,
              east_fit=m[1]/m[0],north_fit=m[2]/m[0],east=diff[0],north=diff[1])
def challenges():
 rows=[];events=[]
 for name,options in [('default',{}),('constant',dict(degree=0)),('no_local',dict(degree=-1)),('short',dict(radius=3.5)),
                      ('broad',dict(radius=8.)),('noclip',dict(clip=0.)),('quadratic',dict(nharm=2)),('quintic',dict(nharm=5))]:
  blocks=collect(**options)
  for z in blocks:calibrate(z)
  if name=='default':
   for z in blocks:
    loc=lin([z]);drop=lin([a for a in blocks if a is not z])
    xy=z.ind@np.array([loc['east'],loc['north']])
    events.append(dict(camp=z.cam.c,cycle=z.j,dx=xy[0],dy=xy[1],**loc,
     omit_dchisq=drop['delta_chisq'],omit_east=drop['east_fit'],omit_north=drop['north_fit']))
  for c in [0,5,16,18]:
   pool=[z for z in blocks if not c or z.cam.c==c]
   for key in ['full','diag','pipeline','1.67','2.35','3.35']:
    ans=lin(pool,key)
    rows.append(dict(reduction=name,camp=c,model=key,**ans))
    if c==0 and(name=='default'or key=='full'):
     print(name,key,np.round([ans[k]for k in ['z','east_fit','north_fit','delta_chisq']],3),flush=True)
 save(BASE/'prf_stability.csv',rows);save(BASE/'prf_jackknife.csv',events)
def inject_scan(limit=190):
 mid=np.median(drawtable(),axis=0)
 rows=[];fail=0;start=time.monotonic();tracked=[]
 for shift in range(-limit,limit+1):
  if 0<abs(shift)<13:continue
  pairs={0:[],1:[]}
  for c,js in CYCLES.items():
   a=frame(c)
   for j in js:
    center=mid[0]+mid[1]*j+shift*CAD
    use=abs(a.t-center)<.16
    h=shape(a.t[use]-center,mid[2],mid[3])
    if len(h)<9 or h.sum()<.40:continue
    k=regression(a,center,mid)
    deltas=shape(k.t-center,mid[2],mid[3])[:,None]*k.model*.001
    for apply in ([0]if shift==0 else [0,1]):
     temp=copy(k)
     if apply:
      temp.res=k.res-deltas
      temp.apres=k.apres-deltas[:,a.ap['2.35']].sum(1)
     try:
      z=window(a,temp,center,mid);z.j=int(j);calibrate(z)
     except ValueError:continue
     pairs[apply].append(z)
  for apply,pool in pairs.items():
   if not pool:continue
   for c in [0,5,16,18]:
    w=[z for z in pool if not c or z.cam.c==c]
    if len(w)<{0:7,5:2,16:2,18:2}[c]:continue
    for key in ['full','2.35']:
     rows.append(dict(shift=shift,inject=apply,camp=c,n=len(w),model=key,**lin(w,key)))
  if (shift+limit)%40==0:print('shift',shift,len(rows),round(time.monotonic()-start,1),'s',flush=True)
 save(BASE/'prf_injections.csv',rows)
 out=[]
 for c in [0,5,16,18]:
  for mode in ['full','2.35']:
   data=[v for v in rows if v['model']==mode and v['camp']==c]
   target=next(v for v in data if v['shift']==0)
   ref=[v for v in data if v['inject']]
   def rank(k):return (1+sum(r[k]>=target[k]for r in ref))/(1+len(ref))
   A=np.array([[v['east'],v['north']] for v in ref])
   g=np.array([target['east'],target['north']]);m=np.median(A,axis=0);cov=np.cov(A.T)
   md=(g-m)@np.linalg.inv(cov)@(g-m)
   rank_med=(1+sum(np.einsum('ij,ij->i',(A-m)@np.linalg.inv(cov),A-m)>=md))/(1+len(ref))
   out.append(dict(camp=c,mode=mode,n=len(ref),estimate=target['estimate'],z=target['z'],
    null_peak=max(v['z']for v in data if v['shift']!=0 and not v['inject']),
    anti_peak=max(-v['z']for v in data if v['shift']!=0 and not v['inject']),
    injection_median=np.median([v['estimate']for v in ref]),east=g[0],north=g[1],median_E=m[0],median_N=m[1],
    debiased_E=g[0]-m[0],debiased_N=g[1]-m[1],sd_E=mad(A[:,0]),sd_N=mad(A[:,1]),
    scatter_ppm=mad(np.array([q["estimate"]for q in ref])),
    radius95_raw=np.quantile(np.linalg.norm(A,axis=1),.95),
    emp_axis95=np.percentile(np.linalg.norm(A-m,axis=1),95),target_delta=target['delta_chisq'],
    dchi_rank=rank('delta_chisq'),md2=md,md_rank=rank_med))
   print('cal',c,mode,len(ref),np.round([g[0],g[1],md,rank_med,rank('delta_chisq')],3),flush=True)
 save(BASE/'prf_injection_summary.csv',out)
if __name__=='__main__':
 challenges()
 if '--inject'in sys.argv:inject_scan()
