"""Inventory accessible ESO programmes and missing source classes without requesting data or dates."""
from gx_pointings import *
def holdings():
    a=group('science_programmes',"SELECT instrument,prog_id,dp_cat,dp_type,count(*) AS n FROM dbo.raw WHERE "+where+" AND dp_cat='SCIENCE' GROUP BY instrument,prog_id,dp_cat,dp_type",12000)
    print('programmes',len(a),len(set(z['prog_id']for z in a)),[z['prog_id']for z in a[:5]],flush=True)
    time.sleep(1)
    b=group('exposed_tables',"SELECT schema_name,table_name,description FROM TAP_SCHEMA.tables WHERE schema_name IN ('dbo','ivoa')")
    print('tables',len(b),[z['table_name']for z in b if any(i in z['table_name'].lower()for i in ('raw','phot','specul','trappist','image'))],flush=True)
    time.sleep(1)
    c=group('facilities',"SELECT instrument_name,obs_collection,count(*) AS n FROM ivoa.ObsCore WHERE facility_name LIKE '%SPECULOOS%' OR facility_name LIKE '%TRAPPIST%' GROUP BY instrument_name,obs_collection")
    print('facilities',len(c),c[:5],flush=True)
if __name__=='__main__':holdings()
