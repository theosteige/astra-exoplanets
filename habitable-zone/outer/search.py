"""Duration-scaled transit search. Test inputs and pre-2018 ground archives are not loaded."""
from common import *
import ctypes as ct,time,traceback,io,subprocess
from scipy.ndimage import maximum_filter1d,uniform_filter1d
from functools import lru_cache
import csv
DEP=Path('observations')
COLS='p epoch z drop chi rating n ns n2 n3 worst best depth qsum nfull ns2 edge first last'.split()
EXCLUDE={52005579,271971130,150428135,420112589,235678745,44898913,198485881}
if Path('../survey/stars.csv').exists():
 EXCLUDE|={int(x['tic'])for x in csv.DictReader(open('../survey/stars.csv')) if x['group']=='control'}
@lru_cache(None)
def kernel():
 lib=Path('fast_kernel.so')
 if not lib.exists() or lib.stat().st_mtime < Path('transit_kernel.cpp').stat().st_mtime:
  subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-shared','-fPIC','transit_kernel.cpp','-o',str(lib)],check=True)
 ptr=ct.c_void_p;i=ct.c_int;d=ct.c_double
 lib=ct.CDLL(str(lib.resolve()))
 lib.intervals.argtypes=[i,ptr];lib.intervals.restype=i
 lib.maps.argtypes=[ptr,ptr,i,d,d,i,i,i,i,i,ptr,d,d];lib.maps.restype=d
 lib.search.argtypes=[ptr,i,i,i,ptr,i,d,d,d,d,ptr,i];lib.search.restype=i
 lib.refine.argtypes=[ptr,i,i,i,ptr,i,d,i,d,ptr];lib.refine.restype=i
 return lib
@lru_cache(None)
def info():
 sig=json.loads(Path('split.sha256.json').read_bytes())
 for name in ['split.csv','target_list.csv','catalog.csv']:assert sha(Path(name).read_bytes())==sig[name]
 g=pd.read_csv('split.csv');g=g[g.discovery&(g.role=='discovery')]
 cat=pd.read_csv('catalog.csv')
 stars={r.tic:r for r in pd.read_csv('target_list.csv').itertuples(index=False)}
 sets={t:set(q.sector) for t,q in g.groupby('tic')}
 eps={t:list(q.itertuples(index=False)) for t,q in cat[cat.tic.isin(stars)&cat.p.gt(.12)&cat.e.notna()].groupby('tic')}
 return stars,sets,eps
def clean(t,y,l,shared,unmask=0.):
 # Remove catalogued transits symmetrically. Center with a short robust baseline only for clipped spikes.
 block=np.zeros(len(t),bool)
 for r in shared:
  if unmask>0 and abs(r.p/unmask-1.)<.003:continue
  width=min(r.width/24. if np.isfinite(r.width) else l.tau*np.cbrt(r.p),.22*r.p)
  block|=abs(phase(t,r.p,r.e))<.77*width
 good=np.isfinite(t+y)&~block
 if good.sum()<50:return
 t=t[good].astype('d');f=y[good].astype('d')
 if not np.all(np.diff(t)>0):
  t,ix=np.unique(t,return_index=True);f=f[ix]
 dt=np.median(np.diff(t))
 med=np.median(f)
 y=1.e6*(f/med-1.)
 wn=mad(np.diff(y))*.707107
 if not np.isfinite(wn) or wn<1. or wn>2.e5:return
 # Temporal isolation test for single-cadence excursions. Never clip sustained transit samples as individual outliers.
 spikes=(abs(y-np.roll(y,1))>8*wn)&(abs(y-np.roll(y,-1))>8*wn)&(abs(np.roll(y,1)-np.roll(y,-1))<3.0*wn)
 spikes[0]=spikes[-1]=False
 return np.ascontiguousarray(t[~spikes]),np.ascontiguousarray(y[~spikes]),float(dt),float(wn)
def load(tic,mode='archive',unmask=0.,raw=False):
 stars,sets,eps=info(); allowed=sets.get(tic,set())
 assert tic not in EXCLUDE
 if mode=='cache':
  with np.load(D/'prep'/f'{tic}.npz') as f:t,y,ss=[f[k]for k in ['t','y','sec']]
  assert set(ss)<=allowed
  out={}
  for s in np.unique(ss):
   k=ss==s
   z=clean(t[k],1.+y[k],stars[tic],eps.get(tic,[]))
   if z is not None:out[int(s)]=z
  return out
 out={}
 for s in sorted(allowed):
  name=DEP/str(tic)/f'{s:03d}.npz'
  if mode in ('supplement','tglc') and not name.exists():name=Path('supplemental')/str(tic)/f'{s:03d}.npz'
  if mode=='tglc' and not name.exists():name=Path('tglc_data')/str(tic)/f'{s:03d}.npz'
  if not name.exists():continue
  m=json.loads(name.with_suffix('.json').read_bytes());b=name.read_bytes()
  assert m['sector']==s and m['tic']==tic and sha(b)==m['extracted_sha']
  with np.load(io.BytesIO(b)) as a:
   t=a['t'];y=a['raw' if raw else 'f']
  z=clean(t,y,stars[tic],eps.get(tic,[]),unmask)
  if z is not None:out[s]=z
 return out
def compute(seq,lo,hi,scale,depthlim,*,full=False,extent=1.74):
 if not seq or hi<=lo:return []
 c=kernel(); pe=[]; fmin=min(b[0][0]for b in seq.values());fmax=max(b[0][-1]for b in seq.values())
 hrs=np.array([.72,.94,1.22,1.57,2.,2.53,3.2,4.,5.1,6.4,8.,10.,12.,14.])
 for h in hrs:
  d=h/24.; pl=max(lo,(d/(scale*1.43))**3);ph=min(hi,(d/(scale*.395))**3)
  if ph<=pl:continue
  bins=360 if h<1.5 else (240 if h<3.9 else 150)
  start=int(fmin*bins)-3;end=int(fmax*bins)+3
  X=np.zeros((end-start+1,4),dtype='f4');ix={1:[],-1:[]};half=int(np.ceil(d*bins*.76))
  bounds=[]
  for sect,(t,y,cad,wn) in seq.items():
   first=int(np.ceil(t[0]*bins));last=int(t[-1]*bins)
   v=c.maps(t.ctypes.data,y.ctypes.data,len(t),d,cad,sect,first,last,start,bins,X.ctypes.data,wn,extent)
   if v<=0:continue
   bounds.append((first-start,last-start))
   for sign in (1,-1):
    z=X[first-start:last-start+1,0]*sign
    if z.max(initial=0.)<2.32:continue
    seed=np.flatnonzero((z>(2.32 if full else 2.58))&(maximum_filter1d(z,2*half+1)==z))
    if not len(seed):continue
    sel=seed[np.argsort(-z[seed])[:(20 if full else 10)]]
    ix[sign].extend(sel+first-start)
  slots=np.asarray(sorted(bounds),dtype="i4")
  assert c.intervals(len(slots),slots.ctypes.data)==0
  for sign in (1,-1):
   u=np.array(ix[sign],dtype='i4')
   if len(u)<2:continue
   u=np.sort(u[np.argsort(-sign*X[u,0])[:(62 if full else 38)]])
   out=np.empty((len(u)*(len(u)-1),len(COLS)),dtype='f8')
   n=c.search(X.ctypes.data,len(X),start,bins,u.ctypes.data,len(u),pl,ph,sign,depthlim,out.ctypes.data,len(out))
   assert n>=0
   if not n:continue
   out=out[:n]
   ind=[]
   for keep in [out[:,6]>=3,out[:,6]==2]:
    q=np.flatnonzero(keep)
    if len(q):ind.extend(q[np.argsort(-out[q,5])[:(80 if full else 36)]])
   if not ind:continue
   a=np.ascontiguousarray(out[ind]);b=np.empty_like(a)
   spread=max(2,int(round((.26 if full else .17)*d*bins)))
   c.refine(X.ctypes.data,len(X),start,bins,a.ctypes.data,len(a),sign,spread,depthlim,b.ctypes.data)
   pe.extend(np.c_[b,np.full((len(b),2),[sign,h])])
 if not pe:return []
 rows=np.array(pe)
 rank=[];seen={1:[],-1:[]}
 for r in rows[np.argsort(-rows[:,5])]:
  p,e,z,drop,chi,score=r[:6];s=int(r[-2]);d=r[-1]/24.
  if score<3.4 or p<lo*.997 or p>hi*1.003:continue
  if len(seen[s])>=28:continue
  # Distinct clocks or genuinely distinct event pairs only.
  if any((abs(phase(r[17],p0,t0))<d*.52 and abs(phase(r[18],p0,t0))<d*.52 and (abs(p/p0-1.)<.01 or (r[6]==n0==2))) for p0,t0,n0 in seen[s]):continue
  rank.append(dict(zip(COLS+['sign','hours'],r)));seen[s].append((p,e,r[6]))
  if len(rank)>=56:break
 return rank
def runone(tic,mode='archive',unmask=0.,full=False):
 stars,_,_=info();h=stars[tic]
 seq=load(tic,mode,unmask)
 maxdepth=((3.5 if not unmask else 12)/(109.08*h.rad))**2*1.e6
 lo=max(3.3,h.p_in*.85);hi=min(168.,h.p_out*1.1)
 if unmask:lo=min(lo,.9*unmask);hi=max(hi,1.1*unmask)
 rows=compute(seq,lo,hi,h.tau,maxdepth,full=full)
 for r in rows:
  r.update(tic=tic,mode=mode,host=h.name,teff=h.teff,R=h.rad,M=h.mass,source=h.source,visited=len(seq),test=h.test_n,unmask=unmask)
  r['rp']=np.sqrt(r['depth']*1.e-6)*h.rad*109.08
  r['flux']=flux_at(r['p'],h.rad,h.mass,h.teff)
  r['hz']='CHZ' if h.p_gh<=r['p']<=h.p_max else ('OHZ' if h.p_in<=r['p']<=h.p_out else 'edge')
  r['dr']=r['hours']/(24*h.tau*np.cbrt(r['p']))
 return rows,seq
def benchmark():
 rows=[]
 for tic,p in [(447061717,44.981713),(92226327,24.737),(443823169,60.779),(102734241,10.905),(332657786,34.005),(166184428,16.336),(75878355,95.853),(356016119,18.793),(150151262,84.84),(261257684,84.),(388804061,32.94),(173103335,44.556)]:
  st=time.monotonic();out,seq=runone(tic,'archive',p,True)
  best=next((r for r in out if abs(r['p']/p-1)<.0015 and r['sign']==1),{})
  pos=next((r for r in out if r['sign']==1),{});neg=next((r for r in out if r['sign']==-1),{})
  print(tic,p,len(seq),'best',pos.get('p'),pos.get('z'),'opp',neg.get('z'),'matched',best.get('z'),round(time.monotonic()-st,2),flush=True)
  rows.extend(out)
 pd.DataFrame(rows).to_csv('controls.csv',index=False)
def survey(mode='cache',start='0',stop='2500'):
 st=time.monotonic();dest=Path('survey')/mode;dest.mkdir(parents=True,exist_ok=True)
 h=pd.read_csv('new_stars.csv' if mode=='archive' else 'target_list.csv')
 if mode=='cache':h=h[h.primary.str.startswith('cache_')]
 outcount=0
 for j,x in enumerate(h.iloc[int(start):int(stop)].itertuples(index=False)):
  tic=x.tic
  if tic in EXCLUDE:continue
  f=dest/f'{tic}.csv';m=dest/f'{tic}.json'
  if m.exists():continue
  if mode=='archive':
   if len(list((DEP/str(tic)).glob('*.npz')))+len(list((DEP/str(tic)).glob('*.absent')))<x.discover_n:continue
  try:
   rows,seq=runone(tic,mode)
   pd.DataFrame(rows).to_csv(f,index=False)
   m.write_text(json.dumps(dict(tic=tic,mode=mode,src=sha(f.read_bytes()),clock=now(),sectors=sorted(seq),nrows=len(rows),nobs=sum(len(v[0])for v in seq.values()))))
   outcount+=1
   a=next((r for r in rows if r['sign']==1),{})
   if j%20==0 or a.get('rating',0)>6.65:print(j,tic,x.name,'sec',len(seq),*[round(a.get(k,0),4)for k in ['p','rp','rating','z','drop','n','n3']],round(time.monotonic()-st,2),flush=True)
  except Exception:traceback.print_exc()
 print(mode,outcount,'processed',round(time.monotonic()-st,2),'sec',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='controls':benchmark()
 else:survey(*sys.argv[1:])
