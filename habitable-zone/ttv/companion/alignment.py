"""Contemporaneous proper motions and nearest associations in two Gaia releases, with a brightness veto."""
from identity import *
def acquire():
 data=json.loads((D/'cones.json').read_text());lookup={r['KIC']:r for r in read(D/'cross.csv')};cat=[lookup[v['KIC']]for v in read(D/'pairs.csv')]
 ids=[data[a['KIC']][0]['source_id']for a in cat]
 assert len(set(ids))==len(cat)==len(data)
 fields=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 cols='source_id,'+','.join(v+suffix for v in fields for suffix in ('','_lower','_upper'))
 for i in range(0,len(ids),115):
  q=tap('ap_'+str(i),f"SELECT {cols} FROM gaiadr4.ap_xp WHERE source_id IN ("+','.join(ids[i:i+115])+')')
  if q is not None:print('A/P',len(q),'of',len(ids[i:i+115]))
def dr3():
 lookup={r['KIC']:r for r in read(D/'cross.csv')};cat=[lookup[v['KIC']]for v in read(D/'pairs.csv')]
 fields='source_id,ref_epoch,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak'
 ids=[v['GaiaDR3']for v in cat]
 for i in range(0,len(ids),40):
  q=tap('dr3_'+str(i),f"SELECT {fields} FROM gaiadr3.gaia_source WHERE source_id IN ("+','.join(ids[i:i+40])+')')
  if q is not None:print('Cross',len(q),'of',len(ids[i:i+40]))
if __name__=='__main__':
 assert sys.argv[1]in ('dr3','acquire')
 if sys.argv[1]=='dr3':dr3()
 else:acquire()

EPOCHS=[2000.,2009.,2010.,2011.,2012.,2013.5,2016.,2017.5,2027.]
def position(a,y):
 dt=y-float(a.get('ref_epoch')or 2000.)
 return float(a['ra'])+float(a.get('pmra')or 0)*dt/3.6e6/math.cos(math.radians(float(a['dec']))),float(a['dec'])+float(a.get('pmdec')or 0)*dt/3.6e6
def sep(a,b,y):
 ra,d=position(a,y);r,e=position(b,y)
 return math.degrees(2*math.asin(math.hypot(math.sin(math.radians(d-e)/2),math.sqrt(math.cos(math.radians(d))*math.cos(math.radians(e)))*math.sin(math.radians(ra-r)/2))))*3600
