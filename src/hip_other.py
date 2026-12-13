"""Queries for alternative observations of HIP 8152."""
from httpdata import *
from urllib.parse import urlencode
import pandas as pd
import io
P=Path('data/hip8152/observations')
GID=5140454049422547200
def gaia(product):
    params=dict(ID=str(GID),RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_STANDARD',FORMAT='csv',RETRIEVAL_TYPE=product,USE_ZIP_ALWAYS='true')
    u='https://gea.esac.esa.int/data-server/data?'+urlencode(params)
    v=document(u,P/(product+'.zip'),lambda v:v[:2]==b'PK')
    import zipfile
    z=zipfile.ZipFile(io.BytesIO(v))
    print(product,len(v),z.namelist()[:2])
def emds():
    e='https://emds.esac.esa.int/service/tap/sync?'
    tabs="SELECT table_name, description FROM TAP_SCHEMA.tables WHERE table_name like '%cheops%'"
    areas="SELECT TOP 500 obs_collection,obs_id,s_ra,s_dec,t_min,t_max,target_name FROM ivoa.ObsCore WHERE 1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',26.209253,-18.401384,0.28))"
    for label,q in [('emds_tables',tabs),('emds_all',areas)]:
        v=document(e+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)),P/(label+'.csv'),lambda v:v[:1]!=b'<')
        print(label,len(v),v[:190])
def fast():
    for sec in (30,97,107,108):
        path=f'tesscurl_sector_{sec}_fast-lc.sh'
        v=document('https://archive.stsci.edu/missions/tess/download_scripts/sector/'+path,P/(path+'.txt'),lambda v:b'curl' in v)
        print(sec,len(v),[x for x in v.decode().splitlines() if '0000000164767175-' in x])
def flags():
    from gaia import query
    x=query(f'SELECT * FROM gaiadr4.all_source_flags WHERE source_id={GID}','hip_all_flags')
    print([f'{k}={v}' for k,v in x.iloc[0].items() if 'epoch' in k or 'nss' in k or 'plan' in k])
if __name__=='__main__':
    jobs={'emds':emds,'flags':flags,'fast':fast,'gaia':lambda:gaia('EPOCH_PHOTOMETRY'),'ccd':lambda:gaia('EPOCH_PHOTOMETRY_CCD'),'rv':lambda:gaia('EPOCH_PARAMETERS_RVS_SINGLE')}
    print(parallel(lambda k:jobs[k](),list(jobs),2))
