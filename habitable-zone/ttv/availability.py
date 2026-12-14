"""Read object-list metadata for Kepler coverage. No Kepler exposures requested."""
from catalogs import *
import xml.etree.ElementTree as ET
DATES=['2009131105131','2009166043257','2009259160929','2009350155506','2010078095331','2010174085026','2010265121752','2010355172524','2011073133259','2011177032512','2011271113734','2012004120508','2012088054726','2012179063303','2012277125453','2013011073258','2013098041711','2013131215648']
def run():
 out={}
 for k in [8463346,11497958,5384713,10027323,11122894,8150320,7455287]:
  name=f'{k:09d}';base=f'kepler/public/lightcurves/{name[:4]}/{name}/'
  assert not any(list(Path('../'+v).glob(f'*{k}*'))for v in ['kepler_scan','kepler_fit','kepler_cache','kepler_reserved'])
  b=fetch(f'list_{k}.xml','https://stpubdata.s3.amazonaws.com/',{'list-type':'2','prefix':base})
  if not b:continue
  root=ET.fromstring(b)
  keys={v.findtext('{*}Key'):int(v.findtext('{*}Size')) for v in root.findall('{*}Contents')}
  out[k]={q:keys.get(base+'kplr'+name+'-'+DATES[q]+'_llc.fits') for q in range(13,18)}
  print(k,out[k])
 save(P/'availability.json',out)
if __name__=='__main__':run()
