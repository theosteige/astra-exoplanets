"""Static Gaia DR4 crosslinks and visit counts. Do not retrieve individual visits or RVs."""
from gx_active import *
FOLD=U/'source';FIELDS='source_id ra dec ref_epoch parallax parallax_error pmra pmdec phot_g_mean_mag phot_g_mean_flux phot_g_mean_flux_error phot_g_n_obs phot_bp_n_obs phot_rp_n_obs astrometric_matched_transits visibility_periods_used ruwe ipd_frac_multi_peak ipd_frac_odd_win unreliable_astrometry unreliable_g_photometry blended ecl_lat b phot_variable_best_class'.split()
JOIN='dr3_source_id angular_distance magnitude_difference probable_match proper_motion_propagation'.split()
def expected():
    a=pool();fields='source_id tic ra16 dec16 pmra pmdec parallax radius G'.split();directions=U/'directions.csv.gz';wanted=[{k:t[k]for k in fields}for t in a]
    if not directions.exists():write(directions,wanted)
    if read(directions)!=wanted or dig(directions)!='0032a884487f8f77189ee8144beb42c31deaba976e8e85215c0009360259ded9':raise ValueError('scope')
    q=read(U/'schema.csv.gz')
    for suffix,cols in [('gaia_source',FIELDS),('dr3_neighbourhood',JOIN)]:
        miss=set(cols)-{r['column_name']for r in q if r['table_name']=='gaiadr4.'+suffix}
        if miss:raise ValueError(miss)
    return [r['source_id']for r in a]
def queries():
    ids=sorted(expected(),key=int);per=190
    for i in range(0,len(ids),per):
        keys=ids[i:i+per]
        sql="SELECT "+','.join(['n.'+t for t in JOIN]+['g.'+t for t in FIELDS])+" FROM gaiadr4.dr3_neighbourhood AS n JOIN gaiadr4.gaia_source AS g ON n.source_id=g.source_id WHERE n.dr3_source_id IN ("+','.join(keys)+")"
        yield i,keys,sql
def run():
    safe();FOLD.mkdir(exist_ok=True)
    for start,ids,sql in queries():
        f=FOLD/('%04d.csv.gz'%start);h=FOLD/('%04d.json'%start)
        if f.exists()and h.exists():
            old=json.loads(h.read_bytes())
            if old['query']!=sql or dig(f)!=old['output']:raise ValueError('receipt')
            continue
        if f.exists()or h.exists():raise FileExistsError('partial')
        rows,receipt=metadata(sql,JOIN+FIELDS)
        if any(r['dr3_source_id']not in ids for r in rows):raise ValueError('scope mismatch')
        write(f,rows);jwrite(h,dict(receipt,n=len(rows),output=dig(f)))
        print(start,len(ids),len(rows),len(set(r['dr3_source_id']for r in rows)),flush=True)
        time.sleep(1.5)
if __name__=='__main__':run()
