"""MAST object listings only, no image or light-curve requests."""
from static import D,DATES,table,m,room
from propose import publish
import xml.etree.ElementTree as ET
import time
def files(k,kind):
 assert kind in ['lightcurves','target_pixel_files']
 mid=k.zfill(9);pix=kind=='target_pixel_files';prefix=f'kepler/public/{kind}/{mid[:4]}/{mid}/'
 name=k+'_tpf.xml'if pix else k+'.xml'
 b=m.fetch(name,'https://stpubdata.s3.amazonaws.com/',{'list-type':'2','prefix':prefix},cap=250000)
 if not b:return
 root=ET.fromstring(b)
 assert root.findtext('{*}IsTruncated')=='false' and root.findtext('{*}Prefix')==prefix
 group={v.findtext('{*}Key'):int(v.findtext('{*}Size'))for v in root.findall('{*}Contents')}
 out={}
 for q in range(1,18):
  target=prefix+'kplr'+mid+'-'+DATES[q]+('_lpd-targ.fits.gz'if pix else'_llc.fits')
  if target not in group:continue
  out[q]=dict(key=target,bytes=group[target],inventory=m.sha(b))
 return out
def run():
 m.P=D/'objects';m.P.mkdir(exist_ok=True)
 out=[]
 for row in table(D/'pool.csv'):
  room();k=row['KIC']
  lc=files(k,'lightcurves');pix=files(k,'target_pixel_files')
  if lc is None or pix is None:continue
  seq=list(map(int,row['ti'].split(',')))
  if seq!=list(lc)or seq!=list(pix):print('unequal',k,seq,list(lc),list(pix),flush=True)
  for q in sorted(set(seq)&set(lc)):out.append(dict(KIC=k,quarter=q,**lc[q],pixel_key=pix.get(q,{}).get('key'),pixel_bytes=pix.get(q,{}).get('bytes'),pixel_inventory=pix.get(q,{}).get('inventory')))
 if out:
  publish('inventory.csv',out)
  print('objects',len(set(r['KIC']for r in out)),len(out),'lc',sum(r['bytes']for r in out),'tpf',sum(bool(r['pixel_bytes'])for r in out),sum(int(r['pixel_bytes']or 0)for r in out))
if __name__=='__main__':run()
