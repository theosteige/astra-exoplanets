"""Longer-period, two- and multi-event templates for bright hosts."""
from search import *
def dense(seq,lo,hi,scale,depthlim,*,full=True,extent=2.15):
 if not seq or hi<=lo:return []
 c=kernel(); pe=[]; fmin=min(b[0][0]for b in seq.values());fmax=max(b[0][-1]for b in seq.values())
 hrs=np.array([.70,.87,1.08,1.34,1.66,2.06,2.55,3.15,3.91,4.85,6.01,7.45,9.23,11.45,14.20])
 for h in hrs:
  d=h/24.; pl=max(lo,(d/(scale*1.31))**3);ph=min(hi,(d/(scale*.43))**3)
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
    if z.max(initial=0.)<1.92:continue
    seed=np.flatnonzero((z>(1.92 if full else 2.58))&(maximum_filter1d(z,2*half+1)==z))
    if not len(seed):continue
    sel=seed[np.argsort(-z[seed])[:(22 if full else 10)]]
    ix[sign].extend(sel+first-start)
  slots=np.asarray(sorted(bounds),dtype="i4")
  assert c.intervals(len(slots),slots.ctypes.data)==0
  for sign in (1,-1):
   u=np.array(ix[sign],dtype='i4')
   if len(u)<2:continue
   u=np.sort(u[np.argsort(-sign*X[u,0])[:(76 if full else 38)]])
   out=np.empty((len(u)*(len(u)-1),len(COLS)),dtype='f8')
   n=c.search(X.ctypes.data,len(X),start,bins,u.ctypes.data,len(u),pl,ph,sign,depthlim,out.ctypes.data,len(out))
   assert n>=0
   if not n:continue
   out=out[:n]
   ind=[]
   for keep in [out[:,6]>=3, out[:,6]==2]:
    q=np.flatnonzero(keep)
    if len(q):ind.extend(q[np.argsort(-out[q,5])[:(60 if full else 36)]])
   if not ind:continue
   a=np.ascontiguousarray(out[ind]);b=np.empty_like(a)
   spread=max(2,int(round((.18 if full else .17)*d*bins)))
   c.refine(X.ctypes.data,len(X),start,bins,a.ctypes.data,len(a),sign,spread,depthlim,b.ctypes.data)
   pe.extend(np.c_[b,np.full((len(b),2),[sign,h])])
 if not pe:return []
 rows=np.array(pe)
 rank=[];seen={1:[],-1:[]}
 for r in rows[np.argsort(-rows[:,5])]:
  p,e,z,drop,chi,score=r[:6];s=int(r[-2]);d=r[-1]/24.
  if score<3.4 or p<lo*.997 or p>hi*1.003:continue
  if sum((n0==2)==(r[6]==2) for p0,t0,n0 in seen[s])>=(22 if r[6]==2 else 32):continue
  # Distinct clocks or genuinely distinct event pairs only.
  if any((abs(phase(r[17],p0,t0))<d*.52 and abs(phase(r[18],p0,t0))<d*.52 and (abs(p/p0-1.)<.01 or (r[6]==n0==2))) for p0,t0,n0 in seen[s]):continue
  rank.append(dict(zip(COLS+['sign','hours'],r)));seen[s].append((p,e,r[6]))
  if len(rank)>=108:break
 return rank
