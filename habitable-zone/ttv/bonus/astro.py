"""Aggregate DR3 stellar properties only. No epoch information or arrays."""
from pages import *
import csv,gzip,re,sys,time
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
FIELDS='source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,phot_bp_rp_excess_factor,ruwe,ipd_frac_multi_peak,duplicated_source,non_single_star,phot_variable_flag,radial_velocity,radial_velocity_error,rv_nb_transits,teff_gspphot,logg_gspphot,ag_gspphot,ebpminrp_gspphot'
def astrom(ids):
 assert 0<len(ids)<=220 and all(re.fullmatch('[0-9]{18,19}',x)for x in ids)
 sql='SELECT '+FIELDS+' FROM gaiadr3.gaia_source WHERE source_id IN ('+','.join(ids)+')'
 query=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql)
 root=D/'astro';root.mkdir(exist_ok=True);p=root/(sha(sql.encode())[:20]+'.csv')
 m=p.with_suffix('.meta.json')
 if p.is_file():
  v=p.read_bytes();assert sha(v)==load(m)['sha256']
  return list(csv.DictReader(v.decode('utf-8-sig').splitlines()))
 req=stamp();r=requests.get(TAP,params=query,timeout=(10,65))
 if r.status_code!=200 or r.content.lstrip().startswith(b'<'):
  print(r.status_code,r.text[:340],flush=True);r.raise_for_status();raise ValueError('DR3 query error')
 v=r.content;rows=list(csv.DictReader(v.decode('utf-8-sig').splitlines()))
 assert len(rows)>0 and set(rows[0])==set(FIELDS.split(','))and {t['source_id']for t in rows}<=set(ids)
 p.write_bytes(v);save(m,dict(url=r.url,requested=req,received=stamp(),sha256=sha(v),bytes=len(v),count=len(rows)))
 print('DR3',p.stem,len(rows),'of',len(ids),flush=True)
 return rows
def ap():
 a=list(csv.DictReader((D/'apex_red.csv').open()))
 use=[]
 for t in a:
  import math
  px=float(t['parallax']);g=float(t['phot_g_mean_mag']);mg=g-10+5*math.log10(px)
  if px/float(t['parallax_error'])>=6 and mg>7.1 and g<19.2:use.append(t['Gaia_ID'].split()[-1])
 return sorted(set(use))
def run(tag,ids,start=0,n=185):
 allrows=[]
 print('Rows',tag,len(ids),flush=True)
 for i in range(start,len(ids),n):
  a=ids[i:i+n]
  try:rows=astrom(a)
  except Exception as e:
   print('Query failed',tag,i,type(e).__name__,str(e)[:60],flush=True);break
  allrows.extend(rows)
 if len(allrows)>0 and len({t['source_id']for t in allrows})==len(ids):
  with (D/(tag+'_astro.csv')).open('w')as h:
   c=csv.DictWriter(h,fieldnames=FIELDS.split(','));c.writeheader();c.writerows(allrows)
if __name__=='__main__':run('apex',ap())
