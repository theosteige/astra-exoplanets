"""Predeclared SPECULOOS-3 evaluations. Only S75 and the public ground data release."""
from spec_get import S,L,T,digest,check,files,GROUND
import test_batch as t,triage
from common import np,pd,phase,mad,Path,json
from scipy.linalg import cho_factor,cho_solve
from scipy.special import softmax
import sys
def clocks():return list(pd.read_csv(S/'clocks.csv').itertuples(index=False))
def tess():
 d=check();obs=pd.DataFrame({'sector':[75]});scores=[];events=[]
 for c in clocks():
  (a,b,sc),used=t.series(c,obs,d);r=t.row(c)
  primary=t.evaluate(a,r);secondary=t.evaluate(sc,r)
  y=dict(clock=c.clock,method=used,depth_ppm=c.depth_ppm,p=c.p,t0_bjd=c.t0_bjd,hours=c.hours)
  for key,res in [('t_',primary),('r_',secondary)]:
   y.update({key+k:v for k,v in res.items() if k!='details'})
   for e in json.loads(res.get('details','[]')):
    n=e['n'];sg=(c.v00+2*n*c.v01+n*n*c.v11)**.5
    events.append(dict(clock=c.clock,aperture=key[0],timing_sigma_min=sg*1440,BJD_TDB=e['btjd']+2457000,**e))
  y['n_positive']=sum(e['dln']>0 for e in json.loads(primary.get('details','[]')))
  y['repeated']=bool(primary and secondary and primary['dln_fixed']>=4. and primary['dln_minus']<0 and primary['zc']>=4 and secondary['dln_fixed']>0 and secondary['zc']>=2.50 and primary['cover']>=.70 and primary['side']>=.15 and y['n_positive']>=2)
  print(c.clock,used,primary.get('nvis'),primary.get('dln_fixed'),primary.get('zc'),secondary.get('dln_fixed'),y['n_positive'],y['repeated'],flush=True)
  if primary and primary['dln_fixed']>=2.:
   p=t.phasecheck(a,r,primary)
   (S/(c.clock+'-s75-phases.json')).write_text(json.dumps(p,indent=1)+'\n')
   y.update({k:v for k,v in p.items()if k!='all_shifts'})
  scores.append(y)
 pd.DataFrame(scores).to_csv(S/'s75.csv',index=False)
 pd.DataFrame(events).to_csv(S/'s75_events.csv',index=False)
if __name__=='__main__'and 's75'in sys.argv:tess()

def ground_data():
 d=check();log=[];seq=[]
 for f in files():
  p=GROUND/f['key'];m=json.loads(p.with_suffix('.json').read_bytes())
  assert digest(p)==m['sha256'] and m['md5']==f['checksum'] and m['utc']>d['utc']
  header=p.read_text().splitlines()[0].replace('_','-').replace('#','').strip()
  ok=header.startswith('BJD-TDB DIFF-FLUX ERROR')
  col=np.loadtxt(p,skiprows=int(ok),usecols=(0,1,2));t0,y0,e0=col.T
  sel=np.isfinite(t0+y0+e0)&(y0>0)&(e0>0)
  t,ind=np.unique(t0[sel],return_index=True)
  f0=y0[sel][ind];med=np.median(f0);y=1.e6*(f0/med-1);err=e0[sel][ind]/med*1.e6
  cad=np.median(np.diff(t));wn=max(mad(np.diff(y))/np.sqrt(2.),np.median(err))
  assert t.max()-t.min()<.60
  log.append(dict(file=p.name,n_raw=len(col),used=len(t),first=t.min(),last=t.max(),cad_s=cad*86400,wn_ppm=wn,time_system='BJD_TDB'if ok else'quarantined_no_header'))
  seq.append((p.name,ok,t,y,cad,wn))
 pd.DataFrame(log).to_csv(S/'ground_inventory.csv',index=False)
 return seq

def window(t,y,cad,wn,center,d):
 # Affine local baseline and same noise mixture as triage.window, widening to ±2.5 durations.
 a,b=np.searchsorted(t,[center-2.5*d,center+2.5*d])
 x=(t[a:b]-center)/d;y=y[a:b]
 expected=d/cad;inside=sum(abs(x)<.5)
 cover=min(1.,inside/expected);wing=min(sum(x<-.53),sum(x>.53))/expected
 desc=dict(inside=inside,cover=cover,wing=wing,full_wn_ppm=wn/np.sqrt(expected))
 if inside<3 or cover<.5 or wing<.15:return desc,None
 h=max(1./16.,cad/d);ix=np.floor((x+2.5)/h).astype(int)
 n=np.bincount(ix);k=n>0
 bx=np.bincount(ix,x)[k]/n[k];by=np.bincount(ix,y)[k]/n[k];by=by-np.median(by)
 if len(bx)<5:return desc,None
 err=wn/np.sqrt(n[k]);ij=np.c_[np.ones(len(bx)),bx]
 w=np.sqrt(.135**2+h**2);q=np.clip((.435+.5*w-abs(bx))/w,0,1)
 if q.max()<.45:return desc,None
 dy=abs(bx[:,None]-bx[None,:]);rdev=wn/np.sqrt(expected)
 byq=np.c_[by,q];C=[]
 for amp,scale in [(0.,1.),(.8,.15),(.8,.75),(2.,.22),(2.,1.1),(5.,.22),(5.,1.1),(13.,1.2)]:
  z=np.sqrt(3.)*dy/scale
  cov=(amp*rdev)**2*(1.+z)*np.exp(-z)+np.diag(err**2)
  ll=cho_factor(cov,check_finite=False);V=cho_solve(ll,np.c_[ij,byq],check_finite=False)
  A=ij.T@V[:,:2];Q=V[:,2:]-V[:,:2]@np.linalg.solve(A,ij.T@V[:,2:]);B=byq.T@Q
  l=-.5*(B[0,0]+2*np.log(np.diag(ll[0])).sum()+np.linalg.slogdet(A)[1]);C.append((l,-B[0,1],B[1,1]))
 return desc,np.array(C)

def estimate(ll,grid):
 j=np.argmax(ll);w=softmax(ll)
 return dict(dln_fixed=ll[120],dln_reversed=ll[40],depth_fit_ppm=grid[j],depth_grid_sd_ppm=np.sqrt(w@(grid-w@grid)**2),z_signed=np.sign(j-80)*np.sqrt(max(0.,2*ll[j])),z_expected=np.sqrt(max(0.,2*max(ll[80:]))))
def ground_trial(seq,c,k=0):
 t0=c.t0_bjd+c.p*k/256.;d=c.hours/24.;grid=np.linspace(-2.,2.,161)*c.depth_ppm
 events=[];usable={}
 for name,ok,t,y,cad,wn in seq:
  n=round(((t[0]+t[-1])*.5-t0)/c.p);mid=t0+n*c.p
  if k and (not ok or (mid<t[0]-.5*d or mid>t[-1]+.5*d)):continue
  if c.type!='control':
   good=abs(phase(t,.71912603,2459790.58344))>.85*.456/24.
   t=t[good];y=y[good]
  err=(c.v00+2*n*c.v01+n*n*c.v11)**.5
  y0=dict(clock=c.clock,file=name,accepted_header=ok,cycle=n,BJD_TDB=mid,timing_sigma_min=1440*err,retained_n=len(t),selected_night=False)
  desc,C=window(t,y,cad,wn,mid,d)if ok else({},None)
  y0.update(desc)
  if C is not None:
   ll=triage.delta(C,grid);y0.update(estimate(ll,grid))
   # Among simultaneous passbands select one using the out-of-model noise floor.
   if n not in usable or desc['full_wn_ppm']<usable[n][0]:
    usable[n]=(desc['full_wn_ppm'],ll,y0)
  events.append(y0)
 summary=dict(clock=c.clock,phase=k,nights=len(usable),n_fixed=0)
 if usable:
  for _,_,y0 in usable.values():y0['selected_night']=True
  ll=np.vstack([v[1] for v in usable.values()])
  summary.update(estimate(ll.sum(axis=0),grid))
  summary.update(n_fixed=sum(ll[:,120]>0),min_dln=min(ll[:,120]))
 return summary,events
def ground():
 seq=ground_data();table=[];rows=[]
 for c in clocks():
  q,events=ground_trial(seq,c);rows.extend(events)
  if q['nights']>=2:
   shifts=[ground_trial(seq,c,k)[0]for k in range(1,256)]
   pd.DataFrame(shifts).to_csv(S/(c.clock+'-ground-phases.csv'),index=False)
   q['n_shifts']=len(shifts);q['n_comparable']=sum(x['nights']>=q['nights'] for x in shifts)
   q['n_exceed']=sum(x.get('dln_fixed',0.)>=q['dln_fixed']for x in shifts)
   q['n_reverse_exceed']=sum(x.get('dln_reversed',0.)>=q['dln_fixed']for x in shifts)
  q['nominal_screen']=bool(q['n_fixed']>=2 and q['z_expected']>=5 and q['dln_fixed']>0)
  print(q,flush=True);table.append(q)
 pd.DataFrame(rows).to_csv(S/'ground_events.csv',index=False)
 pd.DataFrame(table).to_csv(S/'ground.csv',index=False)
if __name__=='__main__'and 'ground'in sys.argv:ground()
