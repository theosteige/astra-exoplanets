"""DR4 aggregate cones and astrophysical parameters for the planning roster only."""
from astro import *
A=D/'modern';A.mkdir(exist_ok=True)
def planned():
 p=list(csv.DictReader(gzip.open(D/'study.csv.gz','rt')))
 return [r for r in p if r['base']=='True'and r['separated']=='True'and float(r['reach'])<=3.2]
def ask(sql,key):
 assert 'epoch_'not in sql.lower()and 'epoch_photometry'not in sql.lower()
 p=A/(key+'.csv');m=p.with_suffix('.meta.json')
 if p.exists():
  b=p.read_bytes();a=load(m);assert a['sha256']==sha(b)and a['sql']==sql
 else:
  t=stamp()
  r=requests.get(TAP,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),timeout=(10,70))
  if r.status_code!=200 or r.content.lstrip().startswith(b'<'):
   raise ValueError(str(r.status_code)+' '+r.text[:200])
  b=r.content;save(m,dict(requested=t,received=stamp(),url=r.url,sha256=sha(b),bytes=len(b),sql=sql));p.write_bytes(b)
  print('RX',key,len(b),flush=True)
 return list(csv.DictReader(b.decode('utf-8-sig').splitlines()))
def fields():
 return ask("select table_name,column_name,description from TAP_SCHEMA.columns where table_name='gaiadr4.gaia_source' and (column_name LIKE '%rv%' or column_name LIKE '%velocity%' or column_name LIKE '%single_star%' or column_name LIKE '%multi_peak%')",'field_names')
def run():
 ids={r['column_name']for r in fields()};print('RV',sorted(ids),flush=True)
 extra=[t for t in 'radial_velocity radial_velocity_error rv_nb_transits rv_amplitude_robust rv_chisq_pvalue rv_renormalised_gof non_single_star'.split()if t in ids]
 fields0='source_id,ref_epoch,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff,ruwe,ipd_frac_multi_peak,phot_variable_flag,phot_variable_best_class'
 names=','.join([fields0]+extra)
 a=planned();print(len(a),'planned')
 for i in range(0,len(a),14):
  g=a[i:i+14]
  where=' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{float(r['ra']):.7f},{float(r['dec']):.7f},0.0113))"for r in g)
  sql='SELECT TOP 5000 '+names+' FROM gaiadr4.gaia_source WHERE '+where
  w=ask(sql,'cone%03d'%i);assert len(w)<5000
  print(i,len(w),flush=True)
if __name__=='__main__':run()
