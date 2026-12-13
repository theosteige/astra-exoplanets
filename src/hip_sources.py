"""Public ESPRESSO provenance independent of the copy used for predictions."""
from httpdata import *
import pandas as pd
from urllib.parse import quote
def direct():
    from dace_query.dace import DaceClass
    from dace_query.spectroscopy.spectroscopy import SpectroscopyClass
    public=SpectroscopyClass(dace_instance=DaceClass(dace_rc_config_path=Path('ref/anonymous')))
    for key in ['HIP8152','TOI-266','TIC164767175','HIP 8152']:
        try:
            x=public.get_timeseries(target=key,rv_sources=None,sorted_by_instrument=False,output_format='pandas')
            print(key,x.shape,flush=True)
            if len(x):
                path=Path('ref/dace_hip8152.csv')
                print(x.columns.to_list()[:28])
                if 'ins_name' in x:print(x.ins_name.value_counts())
                save(path,x.to_csv(index=False).encode())
                save(path.with_suffix('.csv.json'),json.dumps(dict(sha256=sha(path.read_bytes()),time=time.time(),key=key,source='DACE get_timeseries all public RVs')).encode())
                break
        except Exception as e:print(str(e)[:195],flush=True)
def eso():
    sql="SELECT TOP 1000 instrument_name,target_name,t_min,dataproduct_type,obs_id,obs_collection,obs_release_date,calib_level,access_url FROM ivoa.ObsCore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',26.209253,-18.401384,0.00834)) AND dataproduct_type='spectrum'"
    u='https://archive.eso.org/tap_obs/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='+quote(sql)
    document(u,'ref/eso_hip8152.csv',lambda x:b't_min' in x[:256])
    t=pd.read_csv('ref/eso_hip8152.csv')
    print(t.groupby('instrument_name').t_min.agg(['size','nunique','min','max']))
if __name__=='__main__':
    print(parallel(lambda f:f(),[direct,eso],2))
