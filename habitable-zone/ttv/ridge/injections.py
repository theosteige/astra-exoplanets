"""Post-pipeline signed injections on the actual early TGLC sampling."""
from calibrate import *
def chosen():
 a=permitted()[1]
 # First 4 by nominal 1.6 Earth sensitivity, then 20 by stable catalog-key hash.
 bright=sorted(a,key=lambda x:-min(float(x['sn16']),float(x['snTest16'])))[:4]
 lst=sorted([v for v in a if v not in bright],key=lambda x:sha((x['source_id']+'/signed-geometry').encode()))
 return bright+lst[:20]
def trial(st,rad,sign):
 g=st['source_id'];q=obj(st)
 rng=np.random.default_rng(int(sha((g+'/phase/1').encode())[:16],16))
 period=q.p_venus*np.exp(rng.uniform(np.log(1.015),np.log(1.89)))
 epoch=1330.+rng.uniform(0.,period);impact=rng.uniform(.0,.87)
 hours=.0756*24.*q.rad*(period/q.mass)**(1/3)*np.sqrt(1.-impact**2)
 depth=(.0091577*rad/q.rad)**2
 def shape(t):
  u=(t-epoch+period*.5)%period-period*.5;dt=np.nanmedian(np.diff(t))
  use=np.abs(u)*24.<hours+24.*dt
  y=np.zeros(len(t));v=u[use,None]+dt*np.linspace(-.475,.475,20)
  y[use]=np.clip((.5-np.abs(v)*24./hours)/.12,0.,1.).mean(axis=1)
  return y
 cs=curves(st,D/'discovery',inject=lambda t:sign*depth*shape(t))
 nominal=float(np.sqrt(sum(np.sum((depth*shape(v.time)/v.sig)**2)for v in cs)))
 if len(cs)>=2:q0=assess(st,cs,period,epoch,hours,sign=sign)
 else:q0=dict(nsector=len(cs),index=[],match=None,positive_top=[],forced={'n':0,'z':0.})
 return dict(rank=int(st['rank']),tic=st['tic'],g=g,radius=rad,sign=sign,period=period,epoch=epoch,hours=hours,impact=impact,depth=depth,nominal=nominal,**q0)
def all_cases():
 selected=chosen();a=[];path=D/'injected';path.mkdir(exist_ok=True);t0=time.monotonic()
 for st in selected:
  f=path/(st['source_id']+'.json')
  if f.exists()and '--compare'not in sys.argv:b=read(f)
  else:
   b=[trial(st,r,z)for r in (1.6,2.4)for z in (1,-1)]
   compare(f,b)
  a.extend(b)
  print(st['rank'],[(v['sign'],v['radius'],round(v['nominal'],2),v['forced']['n'],v['index'])for v in b],round(time.monotonic()-t0,2),flush=True)
 for subset,u in [('planning',a[:16]),('hash',a[16:]),('all',a),('favorable',[v for v in a if v['nominal']>=9 and v['forced']['n']>=3])]:
  for r in (1.6,2.4):
   for sg in (1,-1):
    b=[v for v in u if v['sign']==sg and v['radius']==r]
    print(subset,r,sg,len(b),sum(bool(v['index'])for v in b),sum(1 in v['index']for v in b),sum(v['forced']['n']>=3 for v in b))
if __name__=='__main__':all_cases()
