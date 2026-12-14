"""Synthetic signed transit injection unit tests. No measured fluxes or target timestamps."""
from engine import *
from filtering import shape,LC
from design import rows
import time,sys,json
ROOT=Path(__file__).resolve().parent
def main():
 cal={int(v['q']):(float(v['start']),float(v['end']))for v in rows(ROOT/'calendar.csv')}
 tests=[('moving',65.3197,802.522,4.85,.121,.078,717.,.55,.54,44.8,181.,[1,2,4,5,7,8,10,11,12,13,14,15,17]),
 ('long',229.832,833.489,7.23,0.,0.,0.,.74,.76,117.,439.,[1,2,3,5,7,8,10,11,12,13,14,16,17])]
 results=[]
 for idx,(title,p,e,d,aa,bb,s,rad,mass,lo,hi,visits)in enumerate(tests):
  ref=dict(P=p,E=e,d=d/24.,A=aa,B=bb,j=0,k=int(s>0.),inner=s,sign=1)
  rng=np.random.default_rng(11339+idx);data=[]
  for q in visits:
   t=np.arange(*cal[q],LC);t=t[(rng.random(len(t))>.028)&(t%30.>1.25)]
   tr=shape(t-times(ref,np.rint((t-ref['E'])/p)),ref['d'])
   y=2.16*tr+rng.normal(size=len(tr));j=np.rint(t/STEP).astype(int)
   u=np.zeros((j[-1]-j[0]+1));v=u.copy();u[j-j[0]]=1.;v[j-j[0]]=y
   data.append((dict(),t,y,y,1.,j[0],j[-1],u,v))
  r=dict(pmin=lo,pmax=hi,R=rad,M=mass,science=1,periods='')
  start=time.process_time();baseline={}
  for sign in (1,-1):
   x=[tuple(e[:-1])+(sign*e[-1],)for e in data]
   raw,checks,total=discover(x,r)
   groups={mode+key:ranked(raw[mode],sg,limit=16)for sg,key in [(sign,'_dip'),(-sign,'_bright')]for mode in raw}
   if sign==1:baseline=groups
   else:
    for mode,v in groups.items():assert [dict(t,sign=-t['sign'])for t in v]==baseline[mode]
   m=groups['smooth_dip'if s else'linear_dip'][0]
   a,b=centers(ref),centers(m)
   off=np.min(abs(a[:,None]-b),axis=1)
   print(title,sign,round(m['P'],6),round(m['z'],3),m['events'],round(np.median(off)/ref['d'],3),total,flush=True)
   if sign==1:
    results.append(dict(mode=title,z=m['z'],P=m['P'],full=m['full'],n=m['events'],fraction=float(np.mean(off<.50*ref['d'])),difference=abs(m['P']-ref['P']),trials=total))
  print(title,'sign reversal exact',round(time.process_time()-start,2),'CPU s',flush=True)
 if sys.argv[1:]==['save']:
  with (ROOT/'bench.json').open('x')as f:print(json.dumps(results,indent=1,allow_nan=False),file=f)
 elif (ROOT/'bench.json').exists():assert json.loads((ROOT/'bench.json').read_text())==results
if __name__=='__main__':main()
