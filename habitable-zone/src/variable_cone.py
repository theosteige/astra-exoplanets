"""Query Gaia DR4 catalog classifications by position and binary periods by identifier."""
from astrometric_field import tap,DEST
from pathlib import Path
import numpy as np,csv,json,sys,time
def screened(tic,ra,dec,r=90.,gmax=21.):
    base=DEST/str(tic);base.mkdir(exist_ok=True,parents=True)
    c=f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{r/3600:.12f}))"
    fields='source_id,ref_epoch,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff,ruwe,ipd_frac_multi_peak,phot_variable_flag,phot_variable_best_class'
    tag='field_'+str(int(r))+'_'+str(int(gmax*10))
    R=tap(tag,f"SELECT TOP 4000 {fields} FROM gaiadr4.gaia_source WHERE {c} AND phot_g_mean_mag<{gmax}",base)
    print(len(R),flush=True)
    if not R:return
    for x in R:
        x['sep']=np.hypot((float(x['ra'])-ra)*np.cos(np.deg2rad(dec)),float(x['dec'])-dec)*3600
    R.sort(key=lambda x:x['sep'])
    print(R[0],flush=True)
    ids=[r['source_id']for r in R if r['phot_variable_flag']=='VARIABLE' or r['sep']<5.]
    print('flagged',[(r['source_id'],round(r['sep'],1),r['phot_g_mean_mag'],r['phot_variable_best_class'])for r in R if r['source_id']in ids][:15],flush=True)
    if not ids:return
    for t in ['vari_eclipsing_binary','vari_planetary_transit','vari_rotation_modulation','gaia_exoplanet_candidates']:
        sql='SELECT TOP 200 * FROM gaiadr4.'+t+' WHERE source_id IN ('+','.join(ids)+')'
        o=tap(tag+'_'+t,sql,base)
        if o:print(t,[(x.get('source_id'),x.get('frequency'),x.get('period'))for x in o[:12]],flush=True)
if __name__=='__main__':screened(sys.argv[1],*map(float,sys.argv[2:]))
