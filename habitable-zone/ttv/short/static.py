"""Only public TAP catalog columns and MAST S3 object key metadata. No object bodies."""
from pathlib import Path
import csv,json,io,sys,hashlib,math,shutil
import xml.etree.ElementTree as ET
import metadata_fetch as m
D=Path(__file__).resolve().parent
DATES=['2009131105131','2009166043257','2009259160929','2009350155506','2010078095331','2010174085026','2010265121752','2010355172524','2011073133259','2011177032512','2011271113734','2012004120508','2012088054726','2012179063303','2012277125453','2013011073258','2013098041711','2013131215648']
def table(p):
 with p.open()as f:return list(csv.DictReader(f))
def names(q):
 return [int(k)for k in q['ti'].split(',')]
def room():
 assert shutil.disk_usage(D).free>12.*2**30
def locations():
 m.P=D/'objects';m.P.mkdir(exist_ok=True)
 out=[]
 for st in table(D/'metadata.csv'):
  room();k=st['KIC'];mid=k.zfill(9);prefix=f'kepler/public/lightcurves/{mid[:4]}/{mid}/'
  b=m.fetch(k+'.xml','https://stpubdata.s3.amazonaws.com/',{'list-type':'2','prefix':prefix},cap=250000)
  if not b:continue
  root=ET.fromstring(b);assert root.findtext('{*}IsTruncated')=='false'and root.findtext('{*}Prefix')==prefix
  group={v.findtext('{*}Key'):int(v.findtext('{*}Size'))for v in root.findall('{*}Contents')};sel=[]
  for q in range(1,18):
   p=prefix+'kplr'+mid+'-'+DATES[q]+'_llc.fits'
   if p in group:sel.append(dict(KIC=k,quarter=q,key=p,bytes=group[p],header_sha256=m.sha(b)))
  if [s['quarter']for s in sel]!=names(st):print('mismatch',k,names(st),[s['quarter']for s in sel],flush=True)
  out.extend(sel)
 with (D/'inventory.csv').open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
 print('Available',len(out),len({o['KIC']for o in out}),sum(o['bytes']for o in out))
def field():
 m.P=D/'field';m.P.mkdir(exist_ok=True)
 stars=table(D/'metadata.csv');seen={}
 for i in range(0,len(stars),13):
  room();batch=stars[i:i+13]
  where=' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{s['ra']},{s['dec']},0.007))"for s in batch)
  fields='source_id,ref_epoch,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff,ruwe,ipd_frac_multi_peak,phot_variable_flag,phot_variable_best_class'
  sql=f"SELECT TOP 8000 {fields} FROM gaiadr4.gaia_source WHERE {where}"
  b=m.fetch(m.sha(sql.encode())[:16]+'.csv','https://gea.esac.esa.int/tap-server/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),cap=5000000)
  if not b or b.lstrip().startswith(b'<'):continue
  q=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))));assert 0<len(q)<8000
  for st in batch:
   ra,dec=float(st['ra']),float(st['dec'])
   select=[]
   for r in q:
    if not r['phot_g_mean_mag']:continue
    a=math.cos(math.radians(float(r['dec'])));dt=2011.5-float(r['ref_epoch'])
    xa=(float(r['ra'])-ra)*a*3600.+float(r['pmra']or 0)*dt/1000.;xb=(float(r['dec'])-dec)*3600.+float(r['pmdec']or 0)*dt/1000.
    sep=math.hypot(xa,xb)
    if sep<=23.:select.append(dict(**r,sep=sep))
   seen[st['KIC']]=sorted(select,key=lambda v:v['sep'])
 print('Cones',len(seen));m.save(D/'cones.json',seen)
if __name__=='__main__':
 assert sys.argv[1:]in (['s3'],['gaia'])
 if sys.argv[1]=='s3':locations()
 else:field()
