"""Discovery-only feasibility examples. Not a fit to measured transit times or a stability test."""
from phase560 import *
import random
import ttvfast
from anchor_test import records
EARTH=1./332946.0487
TWOPI=2.*math.pi
def transit_anomaly(omega,ecc):
 f=np.pi*.5-np.deg2rad(omega)
 E=2.*np.arctan2(np.sqrt(1.-ecc)*np.sin(.5*f),np.sqrt(1.+ecc)*np.cos(.5*f))
 return np.rad2deg(E-ecc*np.sin(E))
def run(n=96,steps=30):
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
 def project(M,a,s):return np.linalg.lstsq(M/s[:,None],a/s,rcond=None)[0]
 def simulate(masses,ecc,omega,step):
  # Target the observed linear periods at the actual selected *discovery* orbit numbers.
  # The initial and final phase residuals merely reconcile osculating periods and the regression epochs.
  p=target.copy();h=epochs.copy();angles=transit_anomaly(omega,ecc)
  for it in range(5):
   ma=(angles-360.*h/p)%360.
   plans=[ttvfast.models.Planet(float(m*EARTH),float(P),float(e),90.,0.,float(om),float(M))for m,P,e,om,M in zip(masses,p,ecc,omega,ma)]
   a=ttvfast.ttvfast(plans,ms,0.,target[0]/step,1630.)['positions']
   errors=[];stats=[]
   for j in range(2):
    sample=np.array([t for i,t in zip(a[0],a[2])if i==j and t>0.])
    exp=t_orig[j];sel=np.argmin(abs(exp[:,None]-sample[None,:]),axis=1)
    if len(np.unique(sel))<len(sel)or max(abs(sample[sel]-exp))>p[j]*.25:return None
    y=(sample[sel]-exp)*1440.;s=sigmas[j];template=templates[j];L=B[j]
    slope=project(L,y,s);res=y-L@slope;h0=template-L@project(L,template,s)
    a0=(res/s)@(h0/s)/((h0/s)@(h0/s))*amp
    phase_fit=project(X[j],y,s);rms=float(np.std(res))
    errors.append(slope/1440.)
    stats.append((float(a0),float(np.hypot(*phase_fit[-2:])),rms,float(np.std(res-h0))))
   errors=np.asarray(errors);h-=errors[:,0];p-=errors[:,1]
   err=float(np.max([np.max(abs(x@dx))for x,dx in zip(B,errors)]))*1440.
   if err<.03:break
  return dict(amp_b=stats[0][1],anti_b=stats[0][0],rms_b=stats[0][2],amp_x=stats[1][1],aligned_x=stats[1][0],rms_x=stats[1][2],rms_mismatch=stats[1][3],minute_error=err,iterations=it+1)
 # Check sign convention in the non-interacting limit.
 s0=simulate(np.array([1.e-7,1.e-7]),np.array([.01,.12]),np.array([190.,222.]),steps)
 assert s0 and s0['iterations']==1 and s0['minute_error']<1.e-3,s0
 seed=8845205;rng=random.Random(seed);out=[];checks=[];fail=[]
 a=(target/365.256)**(2./3.)*ms**(1./3.)
 for j in range(n):
  f=np.array([rng.random(),rng.random()]);omega=np.array([rng.random()*360.,rng.random()*360.])
  for m1,m2 in [(2.,.32),(5.,.32),(10.,.32),(20.,.12)]:
   masses=np.array([m1,m2])
   hill=.5*sum(a)*(sum(masses)*EARTH/(3.*ms))**(1./3.)
   for ecc_cap in [.05,.25]:
    ecc=ecc_cap*f
    clearance=(a[1]*(1.-ecc[1])-a[0]*(1.+ecc[0]))/hill
    z=dict(draw=j,mass_b=m1,mass_x=m2,ecc_cap=ecc_cap,ecc_b=ecc[0],ecc_x=ecc[1],omega_b=omega[0],omega_x=omega[1],clearance_Hill=clearance)
    if clearance<=0.:
     fail.append(dict(**z,reason='radially overlapping'));continue
    q=simulate(masses,ecc,omega,steps)
    if q is None or q['minute_error']>.25:
     fail.append(dict(**z,reason='inaccurate linear period'));continue
    out.append(dict(**z,**q))
    if j<6:
     deep=simulate(masses,ecc,omega,steps*2)
     if deep:checks.append(dict(**z,delta_x=abs(q['amp_x']-deep['amp_x']),delta_b=abs(q['anti_b']-deep['anti_b']),delta_rms=abs(q['rms_x']-deep['rms_x'])))
 summary=[]
 for m in [2.,5.,10.,20.]:
  for c in [.05,.25]:
   vals=[v for v in out if v['mass_b']==m and v['ecc_cap']==c]
   qs={t:[float(v)for v in np.quantile([q[t]for q in vals],[.5,.95,1.])]for t in ['amp_x','aligned_x','amp_b','anti_b','rms_x']}
   summary.append(dict(mass_b=m,ecc_cap=c,N=len(vals),**qs))
   print('mass, eccentricity cap, count, max amplitude and projected timing [min]:',m,c,len(vals),round(qs['amp_x'][-1],3),round(qs['aligned_x'][-1],3),flush=True)
 stats=dict(synthetic=True,explanation='Illustrations only, not an exclusion, posterior or stability result. Regress each synthetic sequence on the discovery event indices only. Fit the phase of the selected template and both quadratures independently. Ignore nonoverlap exceptions and unmodeled bodies. The 20 Earth case is intentionally extreme.',D_template_minutes=amp,superperiod_d=1./abs(freq),epochs_BKJD=epochs.tolist(),target_periods=target.tolist(),discovery_indices=[v.tolist()for v in cycles],seed=seed,draws=n,steps_per_inner_period=steps,stellar_mass=ms,quantiles=[.5,.95,1.],stats=summary,total=len(out),failed=len(fail),reference=['https://github.com/kdeck/TTVFast','https://doi.org/10.1088/0004-637X/787/2/132','https://doi.org/10.3847/0004-637X/821/2/96','https://doi.org/10.3847/1538-3881/aa7140'],control=s0,halfstep_max={t:max(v[t]for v in checks)for t in ['delta_x','delta_b','delta_rms']})
 save(BASE/'dynamics560.csv',out);save(BASE/'dynamics560_check.csv',checks);save(BASE/'dynamics560_rejected.csv',fail)
 (BASE/'dynamics560.json').write_text(json.dumps(stats,indent=1,allow_nan=False)+'\n')
 print('Checks',len(checks),stats['halfstep_max'])
if __name__=='__main__':run()
