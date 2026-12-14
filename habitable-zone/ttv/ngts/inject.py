"""Recovery checks using the actual accepted observing windows. No reserves."""
from dealias import *
SEED='ngts-recovery-v1'
def seed(st):
 return int(sha((SEED+'-'+st['key']).encode())[:16],16)
def sample(stars):
 best=sorted(stars,key=lambda s:-float(s['sn24']))[:12]
 remaining=sorted([s for s in stars if s not in best],key=seed)[:20]
 return best+remaining
def signal(t,p,e,h):
 x=lag(p,t-e)/(h/24.)
 return sum(center_shape(x+u*STEP*24./h)for u in [-.4,-.2,0.,.2,.4])/5.
def design(st,t,f,s,case='HZ'):
 rng=np.random.default_rng(seed(st)+(case!='HZ'))
 lo=float(st['p_venus']);hi=min(float(st['p_mars']),.95*np.ptp(t))
 assert lo<hi
 for i in range(500):
  P=np.exp(rng.uniform(np.log(lo),np.log(hi)));E=(t.min()+t.max())*.5+rng.uniform(-P*.5,P*.5)
  b=rng.uniform(0.,.85);h=1.8149*float(st['rad'])*(P/float(st['mass']))**(1./3.)*np.sqrt(1.-b*b)
  c=signal(t,P,E,h)
  u=events(t,-c,s,P,E,h,1)
  nr=len(u);info=np.linalg.norm(u[:,2]/u[:,3])
  if case=='HZ':break
  if nr>=4 and info>0 and abs(P-round(P))>.03:break
 return dict(P=float(P),E=float(E),D=float(h),impact=float(b),n=nr,nominal_per_ppm=float(info),partial_bins=int(sum(c>0)),draws=i+1)
def summary(res,sg,g,t):
 key='dip'if sg>0 else'bright'
 rows=[]
 for channel in (key,key+'_pair'):
  for j,q in enumerate(res[channel]):
   slip=abs(q['P']-g['P'])*np.ptp(t)/g['P']*24.
   off=abs(lag(g['P'],q['E']-g['E']))*24.
   if slip<=g['D'] and off<=.5*g['D']:
    rows.append(dict(position=j+1,channel=channel,drift=slip,offset=off,rank=q['rank'],score=q['z'],ppm=q['ppm']))
 return dict(top=res[key][0]['rank']if res[key]else None,top_pair=res[key+'_pair'][0]['rank']if res[key+'_pair']else None,matches=rows)
def one(st,paths,case):
 a,t,f,s=read_approved(st,paths)
 g=design(st,t,f,s,case)
 shapes=signal(t,g['P'],g['E'],g['D']);out=[]
 if case=='HZ':
  pairs=[(size,1.e6*(size/109.076/float(st['rad']))**2)for size in (1.6,2.4)]
 elif g['n']>=4:
  dep=11./g['nominal_per_ppm']
  pairs=[(109.076*float(st['rad'])*np.sqrt(dep*1.e-6),dep)]
 else:pairs=[]
 for size,dep in pairs:
  for sg in (1,-1):
   y=f-sg*dep*shapes
   results={}
   for label,alg in [('primary',detect),('dealias',score)]:
    results[label]=summary(alg(st,t,y,s),sg,g,t)
   out.append(dict(radius=size,depth=dep,z_white=dep*g['nominal_per_ppm'],sign=sg,**results))
 return dict(index=int(st['index']),key=st['key'],input=a['array_sha256'],clock=g,results=out,case=case)
def trials(paths):
 # Use the nominal 12 most sensitive science targets and a deterministic
 # hash sample from the remaining approved acquisitions. Sample selection
 # is independent of observational sign or measured precision.
 stars=[s for s in table_rows().values()if s['role']=='science'and(paths.cross[s['key']]['aligned']or s['key']in paths.active and int(s['index'])!=56)]
 selected=sample(stars)
 return [(s,'HZ')for s in selected]+[(s,'covered')for s in selected[:8]]
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--base',type=Path,default=D);a.add_argument('--compare',action='store_true')
 arg=a.parse_args();paths=source_sets(arg.base);access()
 q=D/'injections';q.mkdir(exist_ok=True)
 for st,case in trials(paths):
  if availability(st,paths)not in ('primary','alternate'):print('Pending/rejected',st['index'],flush=True);continue
  n=q/(st['index']+'_'+case+'.json')
  if not arg.compare and n.exists():continue
  before=time.monotonic();j=one(st,paths,case)
  if arg.compare:assert load(n)==j
  else:record(n,j)
  print(st['index'],case,j['clock']['n'],[(round(x['z_white'],1),bool(x['primary']['matches']),bool(x['dealias']['matches']))for x in j['results']],round(time.monotonic()-before,2),flush=True)
