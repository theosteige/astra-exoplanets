"""Alternative local baselines and fixed-period nulls for every preliminary clock, both signs."""
from run import *
from inspect_ranks import evaluate
import math
from math import ceil
def integ(x,d,g):
 a=abs(x);h=.5*d;u=(h-a).clip(0,g)
 return np.sign(x)*np.where(a<h-g,a,h-.5*g-.5*(u*u)/g)
def shape(x,dt,d,ing):
 e=dt/2
 return (integ(x+e,d,d*ing)-integ(x-e,d,d*ing))/dt
def variant(z,raw,half=3.45,order=1,clip=6.,grazing=0.,strict=False):
 d=z['dur'];ing=z['ing'];ep=z['epoch'];p=z['period'];sg=z['sign'];rows=[]
 for sec,t,y,dt,sig in raw:
  step=dt*24.
  for k in range(ceil((t[0]-ep)/p),math.floor((t[-1]-ep)/p)+1):
   center=ep+k*p
   i,j=np.searchsorted(t,center+np.array([-1.,1.])*min(half*d/24.,.46*p))
   x=(t[i:j]-center)*24/d
   if len(x)<9 or min(sum(x<-.6),sum(x>.6))<2 or (abs(x)<.75).sum()<.45*d/step:continue
   r=shape(x*d,step,d,max(ing,grazing))
   if strict and (r.sum()*step/d<.80*(1.-max(ing,grazing)) or min(sum(x<-.75),sum(x>.75))<max(3,d/step)):continue
   a=np.vander(x,N=order+1,increasing=True);q=np.linalg.qr(a,mode='reduced')[0]
   u=(sg*y[i:j]).clip(-clip*sig,clip*sig)
   h=r-q@(r@q);res=u-q@(u@q)
   outer=res[abs(x)>.85];sc=max(sig,.8*s.mad(outer))if len(outer)>=4 else sig
   b=h@h/sc**2
   if b<1.e-8:continue
   rows.append([sec,k,center,len(x),sc,h@u/sc**2,b])
 return np.array(rows).reshape((-1,7))
def single(z,cs,miss):
 raw=s.data_for(cs);ep=z['epoch'];p=z['period'];d=z['dur'];ing=z['ing'];sg=z['sign']
 # Keep same-camera flagged events omitted in all robustness comparisons.
 def keep(v):return v[np.array([(int(c),int(k))not in miss for c,k in v[:,:2]],dtype=bool)]
 a={};main=None
 for key,opt in [('fit',{}),('near',dict(half=2.3)),('long',dict(half=5.7)),('quad',dict(half=4.5,order=2)),('strict',dict(strict=True)),('clip',dict(clip=2.7)),('vshape',dict(grazing=.32))]:
  u=variant(z,raw,**opt);v=keep(u)
  if key=='fit':
   assert np.allclose(u,np.array(z['events']),atol=5e-5),[z['period'],len(u)]
   main=v
  a[key]=s.total(v)
 for name,i in [('slow',main[:,0]<27),('fast',main[:,0]>=27),('odd',main[:,1]%2==1),('even',main[:,1]%2==0)]:
  a[name]=s.total(main[i])
 if len(main)>2:
  w=main[:,5]/np.sqrt(main[:,6]);y=np.argsort(-w,kind='stable')
  a['drop2']=s.total(main[y[2:]])
 n=max(512,min(8192,int(12*p*24/d)))
 times=ep+np.linspace(4*d/24,p-4*d/24,n)
 u=s.phases(s.packed(raw),times,p,d,ing,sg)
 ok=(u[:,2]>=2)&(u[:,1]>0)
 rand=u[ok,0]/np.sqrt(u[ok,1])
 mean=np.median(rand)if len(rand)else 0.
 scale=max(1.,s.mad(rand)if len(rand)else 1.,np.std(rand)if len(rand)else 1.)
 a['null']=dict(n=len(rand),center=mean,mad=(s.mad(rand)if len(rand)else 0.),sd=(np.std(rand)if len(rand)else 0.),high=max(rand,default=0.),low=min(rand,default=0.),pos=sum(rand>4.),neg=sum(rand<-4.),scale=scale)
 return a
def evaluate_all(keep=None):
 rows=[]
 for st in permitted()[1]:
  if keep is not None and int(st['rank'])not in keep:continue
  g=st['source_id'];pre=loadgz(D/'searches'/(g+'.json.gz'));obs=loadgz(D/'local'/(g+'.json.gz'))
  cs=None
  for z in pre['fits']:
   r=evaluate(st,z)
   if r['flags']!='-':continue
   hit=next(q for q in obs if q['index']==z['index'])
   assert len(hit['inquiry'])==z['n']
   miss={(int(e[0]),int(e[1]))for e,v in zip(z['events'],hit['inquiry'])if v['blocked']}
   if cs is None:cs=curves(st,D/'discovery')
   stats=single(z,cs,miss)
   f=stats['fit'];u=stats['null']
   assert np.isclose(f['z'],hit['clean']['z'],atol=1.e-5)
   nref=sum(v['all']['n']>=5 for v in hit['inquiry'])
   sc=u['scale']
   value=lambda k:stats.get(k,{}).get('z',0.)/sc
   m=np.median([value(k)for k in ['fit','near','long','quad','clip','strict','vshape']])
   typ=min(m,f['z']/sc)
   worst=min(value(k)for k in ['near','quad','long','strict','clip'])
   merit=.39*typ+.22*worst+.26*f['dsec']/sc+.13*value('drop2')
   rows.append(dict(rank=int(st['rank']),tic=st['tic'],index=z['index'],sg=z['sign'],period=z['period'],rad=z['rp'],n=z['n'],retained=f['n'],have=nref,nominal=z['adjusted'],adjusted=value('fit'),median=m,low=worst,sector=f['dsec']/sc,drop2=value('drop2'),merit=merit,forecast=r['test'],details=stats))
 return sorted(rows,key=lambda a:-a['merit'])
if __name__=='__main__':
 rows=evaluate_all();savegz(D/'robust.json.gz',rows)
 for sg in [1,-1]:
  a=[x for x in rows if x['sg']==sg]
  print('sign',sg,len(a),'merit>5',sum(y['merit']>5 for y in a),'merit>5.5',sum(y['merit']>5.5 for y in a))
  keys='rank tic index period rad n retained have nominal adjusted median low sector drop2 merit forecast'.split()
  print(' '.join(keys))
  for v in a[:12]:print(' '.join(str(round(v[k],3)) if k!='tic' else v[k]for k in keys))
