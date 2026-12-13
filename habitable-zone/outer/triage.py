"""Symmetric screen of fixed discovery clocks and forecast a subset with disjoint visits.
No test fluxes or time series are accessed here. TESS times in BTJD (BJD TDB−2457000).
"""
from common import *
import search,io,time
from scipy.linalg import cho_factor,cho_solve
from scipy.special import logsumexp,softmax
from functools import lru_cache

@lru_cache(None)
def predict_schedule():
 # Approximate sector times only. Timing from OTHER stars' discovery visits when available.
 # Sector coverage for 110–111 comes from the FFI download scripts.
 g=pd.read_csv('split.csv')
 s=g[g.discovery & (g.role=='discovery')].sort_values(['method','tic'])
 ans={}
 for sec,grp in s.groupby('sector'):
  tests=[]
  for x in grp.itertuples():
   if x.tic in search.EXCLUDE:continue
   f=Path(f'observations/{x.tic}/{sec:03d}.json')
   if not f.with_suffix('.npz').is_file():continue
   m=json.loads(f.read_bytes())
   if m['quality_zero']<300:continue
   assert m['tic']==x.tic and m['sector']==sec
   with np.load(f.with_suffix('.npz')) as a:t=a['t']
   tests.append((t.min(),t.max(),x.tic))
   if len(tests)==4:break
  if tests:ans[sec]=(min(r[0]for r in tests)-.12,max(r[1]for r in tests)+.12,','.join(str(r[2])for r in tests))
 for sec in [110,111]:
  d=json.loads(Path(f'timing/s{sec}.json').read_bytes())
  ans[sec]=(d['start']-.02,d['end']+.02,'FFI')
 return ans

def sector_table():
 ans=predict_schedule()
 pd.DataFrame([[s,*vals]for s,vals in sorted(ans.items())],columns=['sector','start','end','source']).to_csv('timetable.csv',index=False)

def plan():
 s=pd.read_csv('split.csv')
 t=pd.read_csv('timetable.csv')
 q=s[~s.discovery & (s.role=='test')].merge(t,on='sector',how='left')
 assert q.start.notna().all()
 return {tic:list(g.itertuples(index=False)) for tic,g in q.groupby('tic')}

def forecast(row,visits):
 out=[]
 for x in visits:
  n=int(np.ceil((x.start-row.hours/48.-row.epoch)/row.p))
  while row.epoch+n*row.p<x.end+row.hours/48.:
   out.append((x.sector,n,x.method,row.epoch+n*row.p));n+=1
 return out

def window(seq,mid,d):
 t,y,cad,wn=seq
 start,stop=np.searchsorted(t,[mid-2.05*d,mid+2.05*d])
 x=(t[start:stop]-mid)/d;y=y[start:stop]
 exp=d/cad
 if len(x)<8 or sum(abs(x)<.50)<max(.25*exp,2) or sum(abs(x)>.55)<max(.65*exp,3):return
 h=max(1./16.,cad/d)
 ix=np.floor((x+2.05)/h).astype(int);n=np.bincount(ix);k=n>0
 bx=np.bincount(ix,x)[k]/n[k];by=np.bincount(ix,y)[k]/n[k];by=by-np.median(by)
 if len(bx)<7:return
 err=wn/np.sqrt(n[k]);ij=np.c_[np.ones(len(bx)),bx]
 w=np.sqrt((.135)**2+h**2)
 q=np.clip((.435+.5*w-abs(bx))/w,0,1)
 if q.max()<.45:return
 # Prior over noise covariance at fixed discovery geometry. Include both rapid and slow variability.
 dy=abs(bx[:,None]-bx[None,:])
 rdev=wn/np.sqrt(exp)
 byq=np.c_[by,q]; C=[]
 for a,scale in [(0.,1.),(.8,.15),(.8,.75),(2.,.22),(2.,1.1),(5.,.22),(5.,1.1),(13.,1.2)]:
  z=np.sqrt(3.)*dy/scale
  cov=(a*rdev)**2*(1.+z)*np.exp(-z)+np.diag(err**2)
  L=cho_factor(cov,check_finite=False)
  V=cho_solve(L,np.c_[ij,byq],check_finite=False)
  A=ij.T@V[:,:2]
  Q=V[:,2:]-V[:,:2]@np.linalg.solve(A,ij.T@V[:,2:])
  B=byq.T@Q
  l=-.5*(B[0,0]+2*np.log(np.diag(L[0])).sum()+np.linalg.slogdet(A)[1])
  C.append((l,-B[0,1],B[1,1]))
 return np.array(C),min(1.,sum(abs(x)<.50)/exp),min(sum(x<-.53),sum(x>.53))/exp,wn,cad

def delta(C,grid):
 l,b,c=C.T
 return logsumexp(l[:,None]+b[:,None]*grid-.5*c[:,None]*grid**2,axis=0)-logsumexp(l)

def assess(seq,row):
 d=row.hours/24.;dep=row.sign*row.depth
 fgrid=np.linspace(-2.,2.,161);grid=fgrid*dep
 events=[];scores=[]
 for sec,z in seq.items():
  t=z[0]
  n0=int(np.ceil((t[0]-.5*d-row.epoch)/row.p));n1=int(np.floor((t[-1]+.5*d-row.epoch)/row.p))
  for n in range(n0,n1+1):
   mid=row.epoch+n*row.p
   val=window(z,mid,d)
   if val is None:continue
   C,cover,side,wn,cad=val
   if cover<.3:continue
   ll=delta(C,grid)
   j=np.argmax(ll)
   events.append(dict(sec=sec,n=n,btjd=mid,cover=cover,wing=side,wn=wn,cad_m=cad*1440.,z1=np.sign(fgrid[j])*np.sqrt(max(0.,2*ll[j])),amp=grid[j],dln=ll[120],dln_opp=ll[40]))
   scores.append(ll)
 if not scores:return {}
 v=np.vstack(scores);tot=v.sum(axis=0)
 i=80+np.argmax(tot[80:]);aa=v[:,i];strong=int(np.argmax(aa))
 z=np.sqrt(max(0.,2*tot[i]));other=np.sqrt(max(0.,2*(tot-aa[strong])[i]));leave=np.sqrt(max(0.,2*np.max((tot-v[strong])[80:])))
 weight=softmax(tot)
 depstd=np.sqrt(weight@(grid-weight@grid)**2)
 zs=np.array([e['z1']for e in events]);over=np.mean([e['cover']for e in events]);side=min(e['wing']for e in events)
 n2=int((zs>2.).sum());n3=int((zs>3.).sum());nsec2=len(set(e['sec']for e in events if e['z1']>2))
 return dict(nvis=len(events),ntwo=n2,nthree=n3,ns2gp=nsec2,zc=z,dropgp=other,leave=leave,depthgp=abs(grid[i]),sgp=depstd,dln_fixed=tot[120],dln_minus=tot[40],cover=over,side=side,zmin=min(zs),zmax=max(zs),details=json.dumps(events,separators=(',',':')))

def select(a):
 # For long outer periods many aliases hit high-order multiples accidentally.
 # Keep a flagged sensitivity set only when both the frequency and at least
 # one event midpoint differ appreciably. This never clears the prior check.
 m=a['match'].fillna('').str.extract(r'x([0-9.]+) err([0-9.]+) ep([0-9.]+)').astype(float)
 shifted=(m[0]>=1.50)&(m[1]>.00015)&(24.*m[2]>1.50*a.hours)
 a=a[(a['match'].isna()|a['match'].eq('')|shifted)&(a.hz!='edge')&(a.rp<2.82)&a.dr.between(.43,1.36)&(a.uniform>.64)&(a.worst>-1.5)&(a.ns2>=2)&(a.n3>=2)&(a.chi<5.)].copy()
 plans=plan()
 a['tests']=[forecast(x,plans.get(x.tic,[]))for x in a.itertuples()]
 a['ntest']=a.tests.map(len)
 a['early']=a.tests.map(lambda r:sum(t[2]!='cutout'for t in r))
 a=a[(a.n>=3)|((a.ntest>0)&(a.z>=7.))|((a.z>=8)&(a.worst>=5))]
 a=a.sort_values('score',ascending=False)
 b=a[a.ntest>0].groupby(['tic','sign']).head(5)
 c=a[a.ntest==0].groupby(['tic','sign']).head(2)
 return pd.concat([b,c]).sort_values('score',ascending=False)

def run():
 if not Path('timetable.csv').exists():sector_table()
 a=select(pd.read_csv('ranked.csv'));print('screen',len(a),a.tic.nunique(),'trials w/ holdout sectors',sum(a.ntest>0),'per sign',a.groupby('sign').size().to_dict(),flush=True)
 allvals=[];start=time.monotonic()
 for j,(tic,q) in enumerate(a.groupby('tic',sort=False)):
  mode=q.iloc[0]['mode'];seq=search.load(tic,mode,0.,False)
  seqraw=search.load(tic,mode,0.,True) if mode!='cache' else {}
  for r in q.itertuples(index=False):
   out=assess(seq,r)
   if out:
    raw=assess(seqraw,r)
    allvals.append(dict(**r._asdict(),**out,rawzc=raw.get('zc',np.nan),rawdl=raw.get('dln_fixed',np.nan),rawdrop=raw.get('leave',np.nan),rawdep=raw.get('depthgp',np.nan),rawdetails=raw.get('details','')))
  if j%100==0:print(j,len(allvals),round(time.monotonic()-start,2),flush=True)
 b=pd.DataFrame(allvals)
 b['rr']=109.08*b.R*np.sqrt(b.depthgp*1.e-6)
 b['gp_score']=.53*b.zc+.47*b.leave+.16*b.margin.clip(-4,2)-.45*(b.side<.20)-.32*(b.nvis<3)-.4*(b.cover<.82)-.85*(b.rr>2.55)-.45*(b.rawdl<.3*b.dln_fixed)
 b=b.sort_values('gp_score',ascending=False)
 b.to_csv('screen.csv',index=False)
 print('good',b[(b.zc>6)&(b.leave>4)].groupby(['mode','sign']).size().to_dict())
 show=b[(b.ntest>0)&(b.nvis>2)&(b.rr<2.6)].drop_duplicates(['tic','sign'])
 print(show.groupby('sign').head(9)['tic host mode sign p hours rp z zc rawzc leave nvis ntest margin gp_score'.split()].round(3).to_string(index=False))
if __name__=='__main__':run()
