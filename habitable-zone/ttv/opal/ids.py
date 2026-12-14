"""Crosslink host and comparison Gaia parameters by position only."""
from alignment import *
def prepare():
 fields=read(D/'pairs.csv')
 z=json.loads((D/'cones.json').read_text())
 matched={}
 for p in [D/'colors.tsv.gz',D.parent/'frontier/gkr_red.tsv']:
  for w in read(p):
   if w['KIC']in z:matched[w['KIC']]=w
 ids=[z[k][0]['source_id']for k in z]
 assert len(ids)==len(set(ids))==len(fields)
 terms=['teff_gspphot','radius_gspphot','mass_gspphot','radius_flame','mass_flame','lum_flame']
 cols='source_id,'+','.join(v+suffix for v in terms for suffix in ('','_lower','_upper'))
 for i in range(0,len(ids),32):
  q=tap('ap_'+str(i),f"SELECT {cols} FROM gaiadr4.ap_xp WHERE source_id IN ("+','.join(ids[i:i+32])+')')
  if q is not None:print('A/P',len(q),'of',len(ids[i:i+32]))
 cols='source_id,ref_epoch,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak'
 known=set(v['GaiaDR3']for v in matched.values())
 test=sorted(known|set(ids))
 for i in range(0,len(test),34):
  q=tap('dr3_'+str(i),f"SELECT {cols} FROM gaiadr3.gaia_source WHERE source_id IN ("+','.join(test[i:i+34])+')')
  if q is not None:print('Cross',len(q),'of',len(test[i:i+34]))
 prev={v['source_id']:v for p in (D/'static').glob('dr3_*.csv')for v in read(p)}
 rows=[]
 for v in fields:
  k=v['KIC'];source=z[k][0];w=matched.get(k,{});tid=w.get('GaiaDR3')or source['source_id'];pr=prev.get(tid)
  match=sep(pr,source,2011.5)if pr else 999.
  rows.append(dict(**v,source_id=source['source_id'],GaiaDR3=tid,TIC=w.get('TIC',''),kp_sep=sep(v,source,2000.),agreement=match,label='VizieR'if w else 'same ID by coordinates',pmra=source['pmra'],pmdec=source['pmdec'],ra16=position(source,2016.)[0],dec16=position(source,2016.)[1],G=source['phot_g_mean_mag']))
 print('Near DR3+4',sum(r['agreement']<.5 for r in rows),'source count',len(rows))
 write(D/'identity.csv',rows)
if __name__=='__main__':prepare()
