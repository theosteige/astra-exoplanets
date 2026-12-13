"""Gaia data, fetched and cached via ESA TAP."""
from httpdata import *
from urllib.parse import quote
import pandas as pd,numpy as np,io
TAP='https://gea.esac.esa.int/tap-server/tap/sync'
G=Path('data/gaia')
def query(q,name,top=50000,rev=False):
    url=TAP+'?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&MAXREC='+str(top)+'&QUERY='+quote(q)
    f=G/f'{name}.csv.gz'
    buf=document(url,f,lambda a:not a.lstrip().startswith(b'<'),gz=True)
    return pd.read_csv(io.BytesIO(buf),low_memory=False)
def explore(n):
    k='gaiadr4.'+n
    x=query('SELECT TOP 3 * FROM '+k,'sample_'+n)
    print(n,len(x),len(x.columns),','.join(x.columns[:9]),flush=True)
def columns(n):
    k='gaiadr4.'+n
    x=query(f"SELECT column_name, datatype, unit, description FROM tap_schema.columns WHERE table_name='{k}'",'cols_'+n)
    print(n,len(x),flush=True)
def cone(ra,dec,radius,tag,rel=4):
    fields='*'
    if rel==3:
        fields='source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,ruwe,ipd_frac_multi_peak,duplicated_source,non_single_star,phot_variable_flag,radial_velocity,radial_velocity_error,has_epoch_photometry'
    q=f"SELECT TOP 10000 {fields} FROM gaiadr{rel}.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.9f},{dec:.9f},{radius/3600:.9f})) AND phot_g_mean_mag<22.5"
    return query(q,f'dr{rel}_{tag}_{radius}')
def neighbors(tic,rel=4,radius=125):
    h=json.loads(next((Path('data/lc')/str(tic)).glob('*.json')).read_text())
    return cone(h['RA_OBJ'],h['DEC_OBJ'],radius,str(tic),rel)
if __name__=='__main__':
    if sys.argv[1]=='inspect':
        names='gaia_exoplanet_candidates nss_masses nss_two_body_orbit nss_two_body_orbit_supp rvs_two_body_orbit rv_combined_orbital_solutions gaia_source vari_planetary_transit vari_eclipsing_binary nss_multiplicity'.split()
        print(parallel(explore,names,2));print(parallel(columns,names,2))
    if sys.argv[1]=='near':
        names=[int(x) for x in sys.argv[2:]]
        for rel in [4,3]:
            print(parallel(lambda a:neighbors(a,rel),names,2))
