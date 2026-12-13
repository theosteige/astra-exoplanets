"""Static Gaia source and environment queries, with epoch data and RV values excluded."""
from public_records import *
import io
END='https://gea.esac.esa.int/tap-server/tap/sync?'
DEST=Path('refs/gaia_fields')
def tap(tag,sql,folder=DEST):
    b=fetch(folder/(tag+'.csv'),END+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql)))
    if not b:return []
    if b.lstrip().startswith(b'<'):raise ValueError(b[:200])
    records=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
    print(tag,len(records),flush=True)
    return records
def schema():
    for t in ('gaia_source','gaia_source_environment','astrophysical_parameters'):
        q=tap(t,'SELECT column_name,description,unit FROM TAP_SCHEMA.columns WHERE table_name=\'gaiadr4.'+t+'\'')
        print(t,len(q),[a['column_name']for a in q[:12]],flush=True)
if __name__=='__main__' and sys.argv[1]=='schema':schema()
def fields(table):
    return [r['column_name']for r in csv.DictReader((DEST/(table+'.csv')).open())]
def nearby(label,ra,de,radius=72.):
    from math import cos,radians,hypot
    root=DEST/str(label)
    cond=f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{radius/3600:.12f}))"
    q='source_id ref_epoch ra dec ra_error dec_error parallax parallax_error tentative_parallax_bias pmra pmdec pmra_error pmdec_error phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag bp_rp ruwe ipd_frac_multi_peak ipd_gof_harmonic_amplitude astrometric_excess_noise unreliable_astrometry unreliable_g_photometry teff logg mh ag distance_gspphot phot_variable_flag phot_variable_best_class'.split()
    selected=','.join([k for k in q if k in fields('gaia_source')])
    target=tap('sources','SELECT TOP 2000 '+selected+' FROM gaiadr4.gaia_source WHERE '+cond,root)
    if not target:raise ValueError('No usable DR4 target')
    for r in target:r['sep']=hypot((float(r['ra'])-ra)*cos(radians(de)),float(r['dec'])-de)*3600.
    target.sort(key=lambda r:r['sep'])
    nearest=target[0]
    assert nearest['sep']<3.
    sid=int(nearest['source_id'])
    print('target',label,nearest,flush=True)
    print('nearest',[(r['source_id'],r['sep'],r['phot_g_mean_mag'])for r in target[1:4]],flush=True)
    def environment():
        cols=','.join('source_id parent_source_id parent_env_flag ra dec ref_epoch matched matched_to_parent distance_to_parent_source parallax parallax_error pmra pmdec phot_g_mean_mag astrometric_duplicate_source_id'.split())
        result=tap('environment',f'SELECT TOP 2000 {cols} FROM gaiadr4.gaia_source_environment WHERE parent_source_id={sid}',root)
        print('environment matches',result[:3],flush=True)
    def physical():
        cols='teff_gspphot teff_gspphot_lower teff_gspphot_upper teff_msc teff_espucd teff_espucd_lower teff_espucd_upper teff_flame radius_flame radius_flame_lower radius_flame_upper lum_flame lum_flame_lower lum_flame_upper mass_flame mass_flame_lower mass_flame_upper logg_gspphot logg_gspphot_lower logg_gspphot_upper ag_gspphot mh_gspphot'.split()
        a=','.join([k for k in ['source_id']+cols if k in fields('astrophysical_parameters')])
        if ','not in a:return
        print('AP',tap('physical',f'SELECT {a} FROM gaiadr4.astrophysical_parameters WHERE source_id={sid}',root),flush=True)
    def nearIR():
        url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':'II/246/out','-c':f'{ra} {de:+.8f}','-c.rs':'12','-out':'RAJ2000,DEJ2000,2MASS,Jmag,e_Jmag,Hmag,e_Hmag,Kmag,e_Kmag,Qflg,Rflg,Bflg,Cflg','-out.max':'80'})
        raw=fetch(root/'2mass.tsv',url)
        if raw:
            print('2MASS',[line for line in raw.splitlines()if line and not line.startswith(b'#')][-3:],flush=True)
    with ThreadPoolExecutor(3)as t:
        list(t.map(lambda fn:fn(),[environment,nearIR]+([physical]if (DEST/'astrophysical_parameters.csv').exists()else[])))
if __name__=='__main__' and sys.argv[1]=='field':nearby(sys.argv[2],*map(float,sys.argv[3:]))
