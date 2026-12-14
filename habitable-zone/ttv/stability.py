"""Independent short stability diagnostic for the discovery point solutions.

Jacobi coordinate convention as in TTVFast. Newtonian WHFast with 24 steps
per shortest period, fixed dt, the stellar primary only. This is not a
long-term stability proof or a measurement or a change to the sealed score.
References: Rein and Tamayo 2015, https://arxiv.org/abs/1506.01084
"""
from full296 import *
import rebound
def trial(s,fit,years=1000,steps=24):
 pars=s.theta(np.array(fit['x']))
 sim=rebound.Simulation();sim.units=('day','AU','Msun');sim.add(m=s.ms)
 for p,mu,e,w,M,j in pars:sim.add(m=mu*M0,P=p,e=e,omega=np.radians(w),M=np.radians(M),inc=np.pi/2,Omega=0.)
 sim.move_to_com();sim.integrator='whfast';sim.dt=pars[0][0]/steps
 sim.ri_whfast.safe_mode=0
 assert sim.ri_whfast.coordinates=='jacobi'
 a0=np.array([o.a for o in sim.orbits()]);m=np.array([u[1]*M0 for u in pars])
 h=.5*(a0[1:]+a0[:-1])*((m[1:]+m[:-1])/(3*s.ms))**(1./3.)
 sim.exit_min_distance=float(h.min()*.5)
 et=sim.energy();start=float(np.diff(a0).min());emax=drift=amp=0.;sep=gap=np.inf;first_crossing=None;tell='completed'
 for k in range(2*years+1):
  try:
   if k:sim.integrate(k*365.25/2.,exact_finish_time=0)
  except rebound.Encounter:
   tell='close encounter';break
  sim.synchronize()
  obs=sim.orbits();a=np.array([o.a for o in obs]);e=np.array([o.e for o in obs])
  drift=max(drift,float(abs(sim.energy()/et-1)));amp=max(amp,float(np.max(abs(a/a0-1))));emax=max(emax,float(e.max()))
  xyz=np.array([b.xyz for b in sim.particles[1:]])
  sep=min(sep,float(np.min(np.linalg.norm(np.diff(xyz,axis=0),axis=1)/h)))
  gap=min(gap,float(np.min(((a*(1-e))[1:]-(a*(1+e))[:-1])/h)))
  if gap<0 and first_crossing is None:first_crossing=float(sim.t/365.25)
  if emax>=1 or amp>.2:
   tell='large excursion';break
 return dict(method='WHFast',steps_per_inner=steps,point_solution=pars,baseline_years=years,stopped_at_year=sim.t/365.25,status=tell,close_stop_au=sim.exit_min_distance,initial_delta_a_in_hill=(np.diff(a0)/h).tolist(),min_sampled_radial_gap_in_hill=gap,first_radial_overlap_year=first_crossing,min_sampled_adjacent_distance_in_hill=sep,max_e=emax,max_fractional_energy_error=drift,max_fractional_semimajor_change=amp)
def run():
 st=[];models=load('pre296/prediction.json')['models']
 for mode in ['quality','base','clean','delete11']:
  s=System(mode)
  for k in ['known','a44','a49','a55']:
   q=trial(s,models[k][mode]['fit']);st.append(dict(model=k,training=mode,**q))
   print(k,mode,q['status'],np.round([q['stopped_at_year'],q['min_sampled_radial_gap_in_hill'],q['max_e'],q['max_fractional_semimajor_change']],5),flush=True)
   if q['status']!='completed' or q['max_fractional_energy_error']>3.e-6:
    st.append(dict(model=k,training=mode,**trial(s,models[k][mode]['fit'],steps=48)))
   save('stability.json',st)
if __name__=='__main__':run()
