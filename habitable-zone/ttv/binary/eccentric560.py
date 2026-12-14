"""Alternative numerical solve for eccentric synthetic Kepler-560 discovery timing. No new observations."""
from dynamics560 import *
import scipy.optimize as optimize
def conditions():
 k,r,u=case();b=next(v for v in rows(BASE/'kois.csv')if int(v['kepid'])==k)
 ms=float(r['M'])
 d=json.loads(gzip.decompress((BASE/'evidence_detail.json.gz').read_bytes()))['8845205_offset_dip_8']
 epochs=np.array([float(b['koi_time0bk']),u['E']]);target=np.array([u['inner'],u['P']])
 Tb,nB,quarter,Ib,Sb=records(BASE,k,b,'PDC').T
 cycles=[nB.astype(int),np.array([v['n']for v in d['events']])]
 t_orig=[e+cy*p for e,p,cy in zip(epochs,target,cycles)]
 sigmas=[1440./np.sqrt(Ib),np.ones(len(cycles[1]))]
 amp=math.hypot(u['A'],u['B'])*1440.;freq=3./target[0]-5./target[1]
 B=[np.stack([np.ones_like(q),q],axis=1)for q in cycles]
 X=[];templates=[]
 for j,xx in enumerate(t_orig):
  phi=TWOPI*(xx-epochs[1])*freq
  F=np.column_stack((np.sin(phi),np.cos(phi)))
  templates.append(F@np.array([u['A'],u['B']])*1440.*(1. if j else -1.))
  X.append(np.column_stack((B[j],F)))
 return ms,r,target,epochs,cycles,t_orig,sigmas,B,X,amp,templates,Ib,Sb
def fit(s,masses,ecc,omega,step=30,want_times=False):
 ms,r,target,epochs,cycles,t_orig,sigmas,B,X,amp,templates,Ib,Sb=s
 angle=transit_anomaly(omega,ecc)
 def project(M,a,s):return np.linalg.lstsq(M/s[:,None],a/s,rcond=None)[0]
 G=[np.linalg.pinv(L/S[:,None])/S[None,:] for L,S in zip(B,sigmas)]
 def get_plan(v):
  h=epochs+v[[0,2]];p=target+v[[1,3]]/50.
  ma=(angle-360.*h/p)%360.
  return [ttvfast.models.Planet(float(m*EARTH),float(P),float(e),90.,0.,float(om),float(M))for m,P,e,om,M in zip(masses,p,ecc,omega,ma)]
 def track(d,output=False):
  if np.max(abs(d))>12:return None if output else np.asarray(d)
  a=ttvfast.ttvfast(get_plan(d),ms,0.,target[0]/step,1630.)['positions']
  errors=[];ys=[]
  for j in range(2):
   sample=np.array([t for k,t in zip(a[0],a[2])if k==j and t>0.])
   exp=t_orig[j];sel=np.argmin(abs(exp[:,None]-sample[None,:]),axis=1)
   y=sample[sel]-exp
   if max(abs(y))>target[j]*.23:return None if output else d+np.sign(d)*.3
   ys.append(y*1440.);errors.extend((G[j]@y)*np.array([1.,50.]))
  return ys if output else np.array(errors)
 v=optimize.root(track,np.zeros(4),method='hybr',options=dict(eps=1.e-9,xtol=1.e-6,maxfev=30))
 yy=track(v.x,True)
 if not yy:return None
 minute_error=max(np.max(abs(L@(g@y)))for L,g,y in zip(B,G,yy))
 if minute_error>.1:return None
 stats=[];traces=[]
 for j in range(2):
  y=yy[j];s=sigmas[j];template=templates[j];L=B[j]
  res=y-L@(G[j]@y);h0=template-L@(G[j]@template)
  a0=(res/s)@(h0/s)/((h0/s)@(h0/s))*amp
  phase_fit=project(X[j],y,s);rms=float(np.std(res))
  stats.append((float(a0),float(np.hypot(*phase_fit[-2:])),rms,float(np.std(res-h0))))
  traces.append(res)
 # Agreement of the synthetic b timing with observed b minus the fitted constant and slope.
 shift=traces[0]/1440.;score=Sb@shift-.5*Ib@(shift*shift)
 dur=1.816*float(r['R'])*(target/ms)**(1./3.)*np.sqrt(1.-ecc*ecc)/(1.+ecc*np.sin(np.deg2rad(omega)))
 if want_times:return traces
 return dict(amp_b=stats[0][1],anti_b=stats[0][0],rms_b=stats[0][2],amp_x=stats[1][1],aligned_x=stats[1][0],rms_x=stats[1][2],rms_mismatch=stats[1][3],minute_error=minute_error,calls=v.nfev,delta_logL_b=score,central_hours_b=dur[0],central_hours_x=dur[1])
def run():
 s=conditions();m,_,target=s[:3];a=(target/365.256)**(2./3.)*m**(1./3.)
 out=[];fail=[];rng=random.Random(8845205)
 for j in range(156):
  ecc=.25*np.array([rng.random(),rng.random()]);omega=np.array([rng.random()*360.,rng.random()*360.])
  for m1,m2 in [(2.,.32),(5.,.32),(10.,.32),(10.,.15),(20.,.12)]:
   masses=np.array([m1,m2]);hill=.5*sum(a)*(sum(masses)*EARTH/(3.*m))**(1./3.)
   gap=(a[1]*(1.-ecc[1])-a[0]*(1.+ecc[0]))/hill
   z=dict(draw=j,mass_b=m1,mass_x=m2,ecc_b=ecc[0],ecc_x=ecc[1],omega_b=omega[0],omega_x=omega[1],clearance_Hill=gap)
   if gap<=0.:fail.append(dict(**z,reason='radial overlap'));continue
   q=fit(s,masses,ecc,omega)
   if q is None:fail.append(dict(**z,reason='solver did not reach 0.1 minute tolerance'));continue
   out.append(dict(**z,**q))
 print('Solved',len(out),'Rejected',len(fail))
 for m1,m2 in [(2.,.32),(5.,.32),(10.,.32),(10.,.15),(20.,.12)]:
  v=[r for r in out if r['mass_b']==m1 and r['mass_x']==m2]
  w=[r for r in v if r['clearance_Hill']>=3.46 and r['central_hours_x']>3.05 and r['central_hours_b']>1.85 and r['delta_logL_b']>=-4.5]
  print(m1,m2,'all, plausible, max aligned, min residual, plausible max and min:',len(v),len(w),*[round(t,2)for a in (v,w)for t in (max(r['aligned_x']for r in a),min(r['rms_mismatch']for r in a))])
 save(BASE/'eccentric560.csv',out);save(BASE/'eccentric560_rejected.csv',fail)
if __name__=='__main__':run()
