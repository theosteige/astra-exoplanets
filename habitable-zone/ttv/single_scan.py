"""Discovery-only single-clock archive search and replayable alias diagnostics.

Use --controls for earlier stars only. --science requires the independently
released additional roster and the complete discovery receipts. The grid
scores a first-order response and is not an N-body posterior.
"""
from dynamical import *
from eccentric import separated
from collections import defaultdict
from types import SimpleNamespace
import argparse
S=Path('singles')
def tracks(d,w):
 ans={}
 for label,v in [('base',d.Over.eq(0)),('quality',d.Over.eq(0)&((d.Out.astype(int)&57)==0)),('clean',d.Over.eq(0)&d.Out.eq(0)&d['f_O-C'].isna())]:
  if sum(v)<6:continue
  g=d[v];o=obs(g);o.ix=np.flatnonzero(v)
  A=o.x/o.e[:,None];Q=np.linalg.qr(A,mode='reduced')[0];r=(o.r/o.e)
  s=max(1.,mad(np.diff(r))/np.sqrt(2))**.6
  o.sig=o.e*s
  o.W=(np.eye(o.n)-Q@Q.T)/o.sig
  o.scale=s
  ans[label]=o
 return ans
def screen(o,known,w,low,high,verification=False):
 # Sample from both sides of the clock, with a denser interior HZ pass.
 # Interlace a half-step phase for the eccentric cases.
 scan={}
 for start,finish,os,nph,large in [(low,high,7,10,True),(.54*o.p,max(2.4*o.p,high),3,6,False)]:
  if finish<start:continue
  n=int(np.ceil((1/start-1/finish)*min(1050.,max(640.,o.span))*os))
  for p in 1./np.linspace(1/finish,1/start,n+1):
   if not large and low<=p<=high:continue
   if not separated(p,0.,w):continue
   for e,ws in [(0.,[0]),(.045,[0,90,180,270]),(.085,[45,135,225,315]if large else[])]:
    if e and not separated(p,e,w):continue
    for angle in ws:
     for ph in (np.arange(nph)+(0. if not e else (.25 if e<.05 else .75)))/nph:
      key=(float(p),float(ph),e,float(angle))
      t=template([o],w.M.iloc[0],p,ph,ecc=e,omega=angle,steps=22)
      if t is None:continue
      scan[key]=t
 if not scan:return
 par=np.array(list(scan));r=np.array(list(scan.values()))
 return ns(par=par,raw=r,hz=(par[:,0]>=low*(1.-1.e-10))&(par[:,0]<=high*(1.+1.e-10)))
def basis(o,h):
 m=h.raw[:,o.ix]@o.W.T
 n=np.linalg.norm(m,axis=1)
 return ns(X=m/np.maximum(1.e-12,n)[:,None],amp=n,Y=o.W@o.y)
def bounded(score,strength,cap):
 z=np.maximum(0.,np.minimum(cap*strength,score))
 return z*(2*score-z)
def choice(a,mask):
 if not np.any(mask):return None
 return int(np.argmax(np.where(mask,a,-np.inf)))
def record(k,z,g,h,y):
 if k is None:return None
 p,ph,e,w=h.par[k]
 return dict(P=p,phase=ph,e=e,omega=w,raw_amp=z[k]/max(y.amp[k],1e-12),z=z[k],gain=g[k],strength=y.amp[k])
def wild(o,h,y,ix,observed,cap,n=511):
 rng=np.random.default_rng(520+int(o.ko*100));Z=y.X[ix];limit=y.amp[ix,None]
 gid=o.k.astype(int)//3;g,idb=np.unique(gid,return_inverse=True);res={}
 # A blocked sign null and an event-wise null. A few timing clusters
 # cannot support precise p-values even with many simulated signs.
 for lab,inverse in [('event',np.arange(o.n)),('block3',idb)]:
  count=0;ng=int(inverse.max())+1
  total=n if ng>9 else 2**ng
  for j in range(0,total,64):
   countb=min(total-j,64)
   if ng>9:sgn=rng.choice([-1.,1.],size=(ng,countb))
   else:sgn=2.*((np.arange(j,j+countb)[None,:]>>np.arange(ng)[:,None])&1)-1.
   z=Z@(y.Y[:,None]*sgn[inverse])
   count+=int(np.sum(bounded(z,limit,cap).max(axis=0)>=observed-1.e-9))
  res[lab]=dict(groups=ng,exceeds=count,draws=total,p=(count+1.)/(total+1.)if ng>9 else count/total)
 return res
def score_tracks(tracks,h,cap,truth):
 mats={k:basis(v,h)for k,v in tracks.items()};res={}
 for mode,v in list(tracks.items()):
  y=mats[mode]; z=y.X@y.Y; g=bounded(z,y.amp,cap)
  k=choice(g,h.hz)
  if k is None:continue
  def put(j):return record(j,z,g,h,y)
  ng=bounded(-z,y.amp,cap);nn=choice(ng,h.hz)
  allidx=np.ones(len(g),bool); g3=bounded(z,y.amp,3.);free=np.maximum(z,0.)**2
  c=dict(n=v.n,scale=v.scale,primary=put(k),rival=put(choice(g,h.hz&(abs(h.par[:,0]/h.par[k,0]-1.)>.05))),outside=put(choice(g,~h.hz)),mirror=record(nn,-z,ng,h,y),unrestricted=record(choice(z,allidx),z,free,h,y),mass3=record(choice(g3,h.hz),z,g3,h,y),free_hz=record(choice(z,h.hz),z,free,h,y),signed_null=wild(v,h,y,h.hz,g[k],cap))
  if truth:
   at=h.hz&(abs(h.par[:,0]/truth-1.)<.015)
   c['near']=put(choice(g,at));c['within_5pct']=bool(abs(h.par[k,0]/truth-1.)<.05)
  c['matched']={m:float(u.X[k]@u.Y)for m,u in mats.items()}
  drops=[]
  for j in range(v.n):
   keep=np.arange(v.n)!=j
   x=v.x[keep]/v.sig[keep,None];q=np.linalg.qr(x,mode='reduced')[0]
   r=(np.eye(len(x))-q@q.T)/v.sig[keep]
   b=r@h.raw[k,v.ix[keep]];mag=np.linalg.norm(b)
   z0=b@(r@v.y[keep])/max(1.e-12,mag)
   drops.append((int(v.k[j]),float(bounded(z0,mag,cap))))
  c['drop_min']=min(drops,key=lambda x:x[1]);c['drop_max']=max(drops,key=lambda x:x[1])
  # Never treat a sign-flipped search over free phase as independent.
  res[mode]=c
 return res
def run1(w,d,truth=None,interval=None,cap=10.):
 w=w.iloc[:1].copy(); d=d.sort_values('N').reset_index(drop=True)
 assert d.KOI.nunique()==1 and (d.tn<1090.).all()
 t=tracks(d,w)
 if 'base'not in t:return dict(status='less than six non-overlapping events')
 # All slots used for integration only, measured ephemeris from early rows.
 o=t['base'];q=ns(k=d.N.to_numpy(),p=o.p,t0=o.t0,span=o.span)
 lo,hi=interval or (w.P_in.iloc[0],w.P_out.iloc[0])
 h=screen(q,truth,w,lo,hi)
 if h is None or not h.hz.any():return dict(status='no geometrically eligible trials')
 return dict(status='measured',clockP=o.p,truth=truth,n=len(d),lo=lo,hi=hi,cap=cap,trials=len(h.hz),hztrials=int(h.hz.sum()),tracks=score_tracks(t,h,cap,truth))
def run(science):
 if science:
  from singles.discovery import check,result
  a=check();b,j=result(a);assert b==(S/'discovery.csv').read_bytes()and j==load(S/'acquired.json')
  d=pd.read_csv(S/'discovery.csv');m=pd.read_csv(S/'roster.csv')
  assert set(a['allowed'])=={f'{x:.2f}'for x in m.KOI}
  jobs=[(k,None,None,10.)for k in m.KOI]
  out=S/'screen.json'
 else:
  d,m,_=data()
  jobs=[(k,p if k!=448.02 else None,(v1*m.loc[m.KOI==k,'koi_period'].iloc[0],v2*m.loc[m.KOI==k,'koi_period'].iloc[0]),10.)for k,(p,v1,v2)in BENCH.items()]
  out=Path('single_controls.json')
 rows=[];st=time.monotonic()
 for k,truth,interval,cap in jobs:
  w=m[m.KOI==k];q=d[d.KOI==k]
  u=run1(w,q,truth,interval,cap);rows.append(dict(koi=k,**u));save(out,rows)
  print(round(time.monotonic()-st,2),k,u['status'],u.get('trials'),[(key,*[round(v['primary'][x],3)for x in ('P','gain','raw_amp')],round(v['signed_null']['event']['p'],4),round(v['signed_null']['block3']['p'],4))for key,v in u.get('tracks',{}).items()],flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--controls',action='store_true');g.add_argument('--science',action='store_true');run(p.parse_args().science)
