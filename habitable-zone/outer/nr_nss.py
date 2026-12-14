"""Static Gaia DR4 catalogue and period metadata, no epoch data, RVs or photometry."""
from nr_names import *
URLN='https://gea.esac.esa.int/tap-server/tap/sync'
def schema():
    q="SELECT table_name,column_name,description,unit FROM TAP_SCHEMA.columns WHERE table_name LIKE 'gaiadr4.nss_%' OR table_name LIKE 'gaiadr4.%exoplanet%'"
    z=getstatic('nss_schema',URLN,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    print(Counter(x['table_name']for x in z))
    print([v['column_name']for v in z if 'two_body'in v['table_name']][:35])
if __name__=='__main__':schema()
def astrometric():
    lock();a=read(N/'nss_schema.csv.gz');stars=read(N/'scope.csv')
    prefix='gaiadr4.';condition=' WHERE source_id IN ('+','.join(z['source_id']for z in stars)+')'
    tabs=['gaia_exoplanet_candidates','nss_two_body_orbit','nss_multiple_orbits','nss_acceleration_astro','nss_two_body_orbit_supp','nss_masses']
    for tab in tabs:
        fname=N/(tab+'.csv');m=fname.with_suffix('.json')
        if m.exists():continue
        cols=[x['column_name']for x in a if x['table_name']==prefix+tab and x['column_name']in 'source_id solution_type subtype known_system gaia_confirmed_id gaia_candidate_id origin period period_error eccentricity eccentricity_error inclination inclination_error period2 period2_error inclination2 inclination2_error m1 m1_lower m1_upper m2 m2_lower m2_upper flag'.split()]
        assert 'source_id'in cols
        q='SELECT '+','.join(cols)+' FROM '+prefix+tab+condition
        meta,b=get(URLN,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),36)
        if meta.get('status')!=200 or not b.strip()or b.startswith(b'<'):
            jwrite(m,meta);raise RuntimeError(tab)
        r=csv.DictReader(io.StringIO(b.decode('utf-8-sig')));assert r.fieldnames==cols
        data=list(r);fname.write_bytes(b);jwrite(m,dict(meta,n=len(data),output=dig(fname)))
        print(tab,[(z['source_id'],z.get('solution_type',''),z.get('period',''),z.get('m2',''))for z in data],flush=True);time.sleep(1.2)
