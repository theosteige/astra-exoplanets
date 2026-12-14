"""Illustrative stellar sensitivity for the two point hypotheses from discovery.

Published asymmetric stellar margins from Barclay et al. 2015 Table 1.
The split-Gaussian shocks and correlation are a stress test, not the
authors' posterior. Use only in the relevant primary-star hypothesis.
"""
from census import *
def flux(T,R,M,P):
 L=R**2*(T/5772.)**4
 a=(M*(P/365.256)**2)**(1./3.)
 return L/a**2
def run():
 rng=np.random.default_rng(11497958)
 out=[]
 allpred=load('pre296/prediction.json')['models']
 for rho in [0.,.5,.95]:
  z=rng.normal(size=(4,100000))
  t,r,m=np.sqrt(rho)*z[0]+np.sqrt(1.-rho)*z[1:]
  T=3740.+130.*t;R=.480+np.where(r<0,.087,.066)*r;M=.498+np.where(m<0,.087,.067)*m
  good=(T>2600)&(R>.08)&(M>.08)
  T=T[good];R=R[good];M=M[good]
  L=R**2*(T/5772.)**4;H=hz(T,L,M)
  for k in ['a44','a49','a55']:
   v=allpred[k]['quality']['fit'];P=v['P'];F=flux(T,R,M,P);mass=v['mass']*M/.498
   opt=(H[0]<=P)&(P<=H[3]);cons=(H[1]<=P)&(P<=H[2])
   j=dict(assumed_latent_rho=rho,case=k,P=P,N=len(T),nominal_flux=flux(3740.,.480,.498,P),flux_p16_p50_p84=np.percentile(F,[16,50,84]).tolist(),optimistic_fraction=opt.mean(),conservative_fraction=cons.mean(),nominal_mass=v['mass'],mass_at_fixed_ratio_p16_p50_p84=np.percentile(mass,[16,50,84]).tolist(),fixed_ratio_gt10_fraction=np.mean(mass>10.))
   out.append(j)
   print(k,rho,np.round([j['nominal_flux'],j['optimistic_fraction'],j['conservative_fraction'],j['fixed_ratio_gt10_fraction']],3).tolist())
 save('hz296.json',out)
if __name__=='__main__':run()
