"""Known controls, injection tests and flux inversion on early discovery sectors only."""
import search as s
from collect import *
from types import SimpleNamespace
def obj(st):
 return SimpleNamespace(**{k:float(st[k])for k in 'ra dec rad mass lum p_venus p_mars teff tmag'.split()},source_id=int(st['source_id']),name_2mass=st['name_2mass'])
def curves(st,base,history=None,kind='combo',clean=True,inject=None):
 g=st['source_id'];out=[]
 if history is None:
  a=validate(st,base);units={q['role']['sec']:q['role']for q in a['attempts']}
 else:
  a=read(base/(g+'.json'));assert digest(base/(g+'.npz'))==a['extraction_sha256'] and history['star']==st
  units={k:dict(cam=v['camera'],ccd=v['ccd'])for k,v in history['visits'].items()}
 with np.load(base/(g+'.npz'),allow_pickle=False)as f:
  assert set(f.files)==(set(a['accepted'])if history is None else set(units))
  for key in sorted(f.files,key=int):
   v=units[key];arr=f[key];assert int(key)<=55
   if inject is not None:
    shift=inject(arr['t'])
    for x in ['a','p']:arr[x]-=shift
   q=s.build(int(g),arr,int(key),int(v['cam']),int(v['ccd']),kind,clean)
   if q:out.append(q)
 return out
def assess(st,cs,p,e,h,control=False,sign=1,rev=False,**opts):
 r=obj(st);ts=time.monotonic();q=s.scored(r,cs,'control'if control else 'main',**opts)
 if rev:
  backward=s.scored(r,[v.sign(-1)for v in cs],'control'if control else 'main',**opts)
  for sign0 in [1,-1]:
   left=[a for a in q if a['sign']==sign0];right=[dict(b,sign=sign0)for b in backward if b['sign']==-sign0]
   assert left==right,(sign0,len(left),len(right))
 rows=[v for v in q if v['sign']==sign]
 def match(v):
  pk=v['period'];ep=v['epoch']
  if abs(pk/p-1.)>.002:return False
  ts=np.array([cs[0].time[0],cs[-1].time[-1]])
  n=np.rint((ts-e)/p)
  match=e+n*p-ep;delta=abs(match-np.round(match/pk)*pk)
  return np.mean(delta)<.75*h/24.
 ix=[j+1 for j,a in enumerate(rows)if match(a)]
 best=rows[ix[0]-1]if ix else None
 exact=s.measure(s.data_for(cs),e,p,h,.12,sign)[0]
 return dict(ntime=sum(len(v.time)for v in cs),nsector=len(cs),positive_top=rows[:1],index=ix,match=best,forced=exact,reverse=rev)
def standard():
 t0=time.monotonic();rows=[]
 for y in read(D/'controls/index.json'):
  st=y['star'];cs=curves(st,D/'controls',y);z=assess(st,cs,y['P'],y['E'],y['hours'],True,1,True)
  rows.append(dict(name=y['name'],P=y['P'],**z))
  print(y['name'],z['index'],round(z['forced']['z'],2),[(a['method'],round(a['period'],6),round(a['rank'],2))for a in z['positive_top']],round(time.monotonic()-t0,2),flush=True)
 return rows
def compare(p,rows):
 if p.exists():assert read(p)==json.loads(json.dumps(rows,allow_nan=False)),p
 else:record(p,rows)
if __name__=='__main__':
 verify();compare(D/'control_dense.json',standard())
