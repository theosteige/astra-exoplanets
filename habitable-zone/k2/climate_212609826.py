"""Conditional instellation and size, never a habitability probability.
Use the single-star stellar posterior and two independent temperature sensitivities.
"""
from pathlib import Path
from statistics import NormalDist,median
from random import Random
import math,csv,io
PATH=Path('findings/secondary/212609826/combined')
def limits(t):
 # https://arxiv.org/pdf/1404.5292 Table 1. Earth-mass runaway greenhouse
 # used as a reference, no inference of mass from radius.
 coefs=[[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15],
  [1.107,1.332e-4,1.58e-8,-8.308e-12,-1.931e-15],
  [.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16],
  [.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]]
 return [sum(v*(t-5780.)**i for i,v in enumerate(coef))for coef in coefs]
def write(name,data):
 f=PATH/name;dest=io.StringIO();w=csv.DictWriter(dest,fieldnames=list(data[0]),lineterminator='\n')
 w.writeheader();w.writerows(data);b=dest.getvalue().encode()
 if f.exists():assert b==f.read_bytes()
 else:f.write_bytes(b)
def run():
 out=[];sizes=[]
 for model in ['circular','velocity']:
  x=list(csv.DictReader((PATH/(model+'_samples.csv')).open()))
  for prior in ['log','uniform']:
   w=[1. if prior=='log'else float(s['rp_rstar'])for s in x]
   def fraction(key,bound):return sum(v for v,r in zip(w,x)if float(r[key])<=bound)/sum(w)
   sizes.append(dict(model=model,radius_prior=prior,N=len(x),fraction_leq_1p6=fraction('rp_rearth',1.6),
    fraction_leq_2p5=fraction('rp_rearth',2.5),grazing=1.-fraction('grazing',0)))
  for name,t,err in [('TIC',3158,157),('HU',3435,138)]:
   rng=Random(212609826);inside=0;conservative=0;values=[]
   for r in x:
    for _ in range(8):
     T=rng.gauss(t,err)
     if not 2600.<T<7200.:continue
     S=float(r['star_radius'])**2*(T/5772.)**4/float(r['a_au'])**2
     rv,rg,mg,em=limits(T)
     values.append(S);inside+=em<=S<=rv;conservative+=mg<=S<=rg
   v=sorted(values);n=len(v)
   pl=limits(t)
   out.append(dict(family=model,temperature_source=name,teff=t,teff_sigma=err,recent_venus=pl[0],
     runaway=pl[1],max_greenhouse=pl[2],early_mars=pl[3],n_valid=n,
     optimistic_fraction=inside/n,conservative_fraction=conservative/n,
     **{'s_'+k:v[int(q*n)]for q,k in zip([.025,.16,.5,.84,.975],['025','16','50','84','975'])}))
 write('climate_uncertainty.csv',out);write('size_sensitivity.csv',sizes)
if __name__=='__main__':run()
