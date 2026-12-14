"""Estimate unresolved dilution and eclipses allowed by Gaia G and RP. Neither
band is a TESS PRF. These numbers cannot eliminate background eclipsing binaries."""
from freeze import *
import math
def per(r):
 tic=r['tic'];g=r['source_id'];period=r['period'];depth=r['depth_ppm'][2]/1.e6
 cat=read(D/'literature'/tic/'supplement.json')['cone'];star=next(x for x in cat if x['source_id']==g)
 selected=[]
 for q in cat:
  if q['source_id']==g:continue
  sep=math.hypot((float(star['ra'])-float(q['ra']))*math.cos(math.radians(float(star['dec']))),float(star['dec'])-float(q['dec']))*3600
  if sep<=32.:selected.append([q,sep])
 result=[]
 for q,sep in selected:
  y=dict(gaia=q['source_id'],sep=sep,status=q['phot_variable_flag'])
  for band in ['g','rp']:
   k='phot_'+band+'_mean_mag'
   if not q[k]:continue
   ratio=lambda z:10**(.4*(float(star[k])-float(z[k])))
   qtotal=1.+sum(ratio(z)for z,_ in selected if z[k])
   # Both limiting assumptions are simple geometric proxies. Raw EBs may
   # produce depths of order unity and a PSF extraction can suppress flux.
   y[band]=dict(ratio=ratio(q),flux_share=ratio(q)/qtotal,required_eclipse=depth*qtotal/ratio(q),subtracted_mean_limit=depth/ratio(q),corrected_radius=r['planet_r'][2]*math.sqrt(qtotal))
  result.append(y)
 return dict(tic=tic,period=period,depth=depth,neighbors=result)
if __name__=='__main__':
 out=[]
 for r in json.loads(gzip.decompress((D/'posterior.json.gz').read_bytes())):
  if r['sign']!=1:continue
  x=per(r);out.append(x)
  print(x['tic'],round(x['period'],3),[(y['gaia'],round(y['sep'],2),*[round(y[b]['required_eclipse'],3)if b in y else None for b in ['g','rp']])for y in x['neighbors']][:5])
 q=D/'blends.json'
 if q.exists():assert read(q)==out
 else:write(q,out)
