"""Synthetic noise only. Unit check both signs and a period with nonzero timing drift."""
from engine import *
from filtering import shape,LC
import sys,json,time
def main():
 ref=dict(P=38.712123,E=813.529,d=2.4/24.,A=.061,B=.031,j=0,k=1,inner=536.9,sign=1)
 # Fixed quarter-sized gaps. Include the control in both signs in identical noise.
 rng=np.random.default_rng(1129394);data=[]
 for i in (0,1,2,4,5,6,8,9,10,12,13,14,15):
  t=np.arange(130.+90*i,217.+90*i,LC)
  t=t[(rng.random(len(t))>.025)&(t%30>1.1)]
  tr=shape(t-times(ref,np.rint((t-ref['E'])/ref['P'])),ref['d'])
  sig=tr*1.75+rng.normal(size=len(tr));j=np.rint(t/STEP).astype(int)
  u=np.zeros((j[-1]-j[0]+1));v=u.copy();u[j-j[0]]=1.;v[j-j[0]]=sig
  data.append((dict(),t,sig,sig,1.,j[0],j[-1],u,v))
 r=dict(pmin=20.,pmax=83.,R=.34,M=.32,science=1,periods='')
 start=time.process_time();record={}
 for sign in (1,-1):
  xx=[tuple(e[:-1])+(sign*e[-1],) for e in data]
  raw,checks,total=discover(xx,r)
  groups={mode+key:ranked(raw[mode],sg,limit=12)for sg,key in [(sign,'_dip'),(-sign,'_bright')]for mode in raw}
  if sign==1:record=groups
  else:
   for mode,values in groups.items():
    assert [dict(v,sign=-v['sign'])for v in values]==record[mode],mode
  for mode,values in groups.items():print(sign,mode,round(values[0]['P'],6),round(values[0]['z'],3),round(values[0]['inner'],2),flush=True)
  best=groups['smooth_dip'][0];assert abs(best['P']-ref['P'])<.01 and best['z']>9
  assert np.median(abs(centers(best)-centers(ref)))<.35*ref['d']
  assert abs(best['inner']/ref['inner']-1)<.15;print('calls',total,'CPU seconds',round(time.process_time()-start,2),flush=True)
 print('Reversal and bounded-timing unit test passed.')
if __name__=='__main__':main()
