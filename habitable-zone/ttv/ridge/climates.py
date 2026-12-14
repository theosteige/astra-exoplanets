"""Optimistic period bounds under alternative luminosity estimates. Constant mass
and zero extinction. This is a host sensitivity study, not a posterior on climate."""
from freeze import *
import math
INNER=[1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]
OUTER=[.32,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]
def flux(te,coef):
 return sum(y*(te-5780.)**i for i,y in enumerate(coef))
def bounds(l,te,m,p):
 a=(m*(p/365.25)**2)**(1./3)
 inner,outer=[flux(te,c)for c in [INNER,OUTER]]
 return dict(teff=te,lum=l,flux=l/a**2,venus=inner,mars=outer,inner_period=365.25*(l/inner)**.75/math.sqrt(m),outer_period=365.25*(l/outer)**.75/math.sqrt(m),inside=outer<l/a**2<inner)
def one(rank,period):
 st=table(D/'roster.csv')[rank-1];tic=st['tic'];g=st['source_id'];folder=D/'literature'/tic
 cat=read(folder/'target.json')
 band={x['band']:(float(x['value']),float(x['value_e']or '0'))for x in cat['magnitudes']if x['band']in ('J','K','H','V')}
 sid=next(r for r in table(folder/'dr4.csv')if r['source_id']==g)
 te=float(st['tic_teff']);r=float(st['tic_rad']);m=float(st['tic_mass'])
 m0=float(st['mass']);r0=float(st['rad']);u=float(st['teff'])
 result={'proxy':bounds(float(st['lum']),u,m0,period)}
 assert abs(float(st['p_venus'])-result['proxy']['inner_period'])<1.e-5
 def black(name,t):
  result[name]=bounds(r*r*(t/5772.)**4,t,m,period)
 black('tic',te)
 if sid['teff']:black('dr4',float(sid['teff']))
 if (folder/'dr3_host.csv').exists():black('dr3',float(table(folder/'dr3_host.csv')[0]['teff_gspphot']))
 plx=float(sid['parallax']);modulus=10.-5*math.log10(plx)
 if 'V'in band:
  # Corrected Table 3, Mann et al. ApJ 819, 87 (2016).
  for dv,tag in [(0,''),(-band['V'][1],'_blue'),(band['V'][1],'_red')]:
   x=band['V'][0]+dv-band['J'][0]
   for mag,bc in [('J',.8694+.3667*x-.02920*x*x),('K',1.421+.6084*x-.09655*x*x+.006263*x**3)]:
    l=10.**(.4*(4.74-(band[mag][0]-modulus+bc)))
    result['mann_'+mag+tag]=bounds(l,te,m,period)
 return dict(rank=rank,tic=tic,g=g,parallax=plx,period=period,bands=band,estimates=result)
def run():
 rows=[]
 for x in json.loads(gzip.decompress((D/'posterior.json.gz').read_bytes())):
  if x['sign']<0:continue
  r=one(x['rank'],x['period']);rows.append(r)
  print(r['tic'],round(r['period'],4),[(k,round(v['inner_period'],2),round(v['outer_period'],2),v['inside'])for k,v in r['estimates'].items()if 'blue'not in k and 'red'not in k])
 return rows
if __name__=='__main__':
 r=run();p=D/'climates.json'
 if p.exists():assert read(p)==json.loads(json.dumps(r))
 else:p.write_text(json.dumps(r,indent=1)+'\n')
