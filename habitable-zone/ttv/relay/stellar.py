"""Published static stellar solutions. Never fetch timing or photometric series."""
from identity import *
url='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
def query(tag,statement):
 name='static/'+tag+'.csv'
 b=fetch(name,url,dict(query=statement,format='csv'),cap=2_000_000)
 return read(D/name)if b else []
def run():
 schema=query('star_fields',"select column_name from tap_schema.columns where table_name='stellarhosts'")
 print(len(schema),'published stellar fields',flush=True)
 av={v['column_name']for v in schema}
 props='hostname st_refname sy_refname sy_snum sy_pnum st_spectype st_teff st_tefferr1 st_tefferr2 st_rad st_raderr1 st_raderr2 st_mass st_masserr1 st_masserr2 st_lum st_lumerr1 st_lumerr2 st_met st_meterr1 st_meterr2 st_logg st_dens sy_dist sy_plx tic_id gaia_dr3_id'.split()
 fields=[v for v in props if v in av];print(fields,flush=True)
 assert {'hostname','st_teff','st_mass','st_rad'}.issubset(fields)
 names=sorted({q['hostname']for q in read(D/'all_ps.csv')})
 sql="select "+','.join(fields)+" from stellarhosts where hostname in ("+','.join("'"+n+"'" for n in names)+")"
 rows=query('nea_stellar',sql)
 assert rows and all(v['hostname']in names for v in rows);print(len(rows),'stars',len({v['hostname']for v in rows}))
if __name__=='__main__':run()
