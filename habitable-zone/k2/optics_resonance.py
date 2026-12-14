"""Recover the grazing C5 K2-146 c clock after removing inner planet b."""
import numpy as np,math
from search import STEP,templates
from optics_timing import OUT,RES,process,measure,save

def scan(tag,obs):
 t,y,mask,sig=obs
 ref=t[0];end=int((t[-1]-ref)/STEP)+1
 phases=np.arange(ref,ref+4.08,STEP)
 rows=[];periods=np.arange(3.88,4.08,.0004)
 for h in (.55,.75,1.,1.25):
  _,end,z,w,c,s=templates((t,y,sig,[]),5,ref,end,h/24.)
  z=np.append(z,0.);w=np.append(w,0.)
  scores=[];cycles=np.arange(20)
  for i in range(0,len(periods),12):
   p=periods[i:i+12,None,None]
   dt=(phases[None,:,None]-ref+p*cycles)
   ix=np.minimum(np.round(dt/STEP).astype(int),end)
   b=np.sum(z[ix]*w[ix],axis=2)/np.sqrt(np.maximum(1.e-15,np.sum(w[ix]**2,axis=2)))
   b[phases[None,:]>=ref+p[:,:,0]]=0
   scores.append(b)
  b=np.concatenate(scores)
  for sign in (1,-1):
   j,k=np.unravel_index((sign*b).argmax(),b.shape)
   rows.append(dict(source=tag,dur_h=h,sign=sign,epoch=phases[k],period=periods[j],score=sign*b[j,k]))
 return rows
def run():
 obs=process(RES,'catalog')[0][5][1]
 a=[row for tag,v in obs.items()for row in scan(tag,v)]
 candidate=max((x for x in a if x['source']=='K2SFF'and x['sign']==1),key=lambda x:x['score'])
 print(candidate,flush=True)
 assert abs(candidate['epoch']-2310.67012)<.00001 and abs(candidate['period']-4.0072)<.00001 and candidate['dur_h']==.55
 save(OUT/'c5_grazing.csv',a)
if __name__=='__main__':run()
