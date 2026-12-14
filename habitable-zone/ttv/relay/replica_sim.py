"""Exercise every family path with artificial quarters and prior D data. Never reads test inputs."""
from replication import *
import time
def make(plan,analog=False,intervention=0,offset=0):
 table=allocation()[0];rng=np.random.default_rng(908227+offset)
 out={};tr=load(BASE/'trial_index.json')
 for k,r in table.items():
  if not int(r['science']):continue
  anchor=next(x['known']for x in plan if x['KIC']==k)
  inp=[]
  if analog:
   _,d=discovery(k)
   original=list(loaded(k,BASE/'derived'))
   for source,item in zip(d,ready(k,original)):
    assert source[0]['q']==item[0]['q']
    for a,b in zip(source[1:],item[1:]):assert np.array_equal(a,b)
  for q in map(int,r['test'].split()):
   a,b=CAL[q];t=np.arange(a+.012,b-.01,LC)
   if analog:
    xy=[z for z in d if z[0]['q']%4==q%4 and np.ptp(z[1])>60.]
    if not xy:xy=[z for z in d if np.ptp(z[1])>60.]
    z,t,y,s,sd,*rest=xy[(offset+q)%len(xy)]
    length=b-a
    t=a+((t-t[0]+length*rng.uniform())%length);idx=np.argsort(t)
    t=t[idx];y=y[idx].copy();s=s[idx].copy()
    # Drop a possible wrapped partial day to avoid an artificial seam in a full-D analogue.
    valid=np.r_[True,np.diff(t)>LC*.65];t=t[valid];y=y[valid];s=s[valid]
    good=np.r_[True,np.diff(np.rint(t/STEP))>0.]
    t=t[good];y=y[good];s=s[good]
   else:
    keep=rng.random(len(t))>.053
    if intervention==0:keep&=np.abs(t-.5*(a+b))>.8
    t=t[keep];sd=150.
    y=sd*rng.normal(size=len(t))+450.*np.sin(t*2.*np.pi/19.)
    s=y+sd*.25*rng.normal(size=len(t))
   relative=residual(t,anchor['P'],anchor['E'])
   loss=shape(relative,anchor['d'])*max(330.,1.5*sd)
   if k==usp.STAR:loss+=usp.profile(t)*355.
   for m in tr:
    if m['KIC']!=k or m['key']not in HIGHLIGHT:continue
    u=m['clock'];h=shape(residual(t,u['P'],u['E']),u['d'])
    loss+=intervention*u['sign']*max(350.,1.65*sd)*h
   p=(1.-(y+loss)/1.e6);sap=(1.-(s+loss)/1.e6)
   inp.append((dict(q=q,CHANNEL=100+q%4,CROWDSAP=1.),t,sap,p))
  out[k]=inp
 return out
def run(mode):
 plan=load(BASE/'trial_index.json');params=np.fromfile(BASE/'trial_draws.f64',dtype='<f8').reshape(FAMILY,512,3)
 scenarios={'artificial':[(False,0,0),(False,1,0),(False,-1,0)],'rotated':[(True,0,1),(True,0,2),(True,0,3)]}[mode]
 result=[]
 for analog,intervention,offset in scenarios:
  start=time.monotonic()
  source=make(plan,analog,intervention,offset)
  values=summarize(source,plan,params,phases=16383 if not analog or offset!=1 else PHASES,seed=398244+offset)
  key=[t for t in values['science']if t['key']in HIGHLIGHT]
  ctrl=sum(v['pass_control']for v in values['controls'].values())
  print(mode,intervention,offset,'active',values['active'],'known',ctrl,'strong controls',[(t['key'],t['status'],round(t['signed_z'],3),t['n'])for t in key],'null max/99.5%',[(round(u['both']['maximum'],3),round(u['both']['quantiles'][4],3))for u in values['null'].values()],'elapsed',round(time.monotonic()-start,1),flush=True)
  result.append(dict(intervention=intervention,offset=offset,result=values))
 (BASE/f'replica_{mode}.json.gz').write_bytes(gzip.compress(json.dumps(result,indent=1,allow_nan=False).encode(),mtime=0))
if __name__=='__main__':run(sys.argv[1])
