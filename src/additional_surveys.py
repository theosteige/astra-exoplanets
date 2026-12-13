"""Search ESO NGTS, NASA SWASP, KELT time-series catalogues by position.
Public cone search only. Retain time-series identifiers for verifiability.
"""
from httpdata import *
from urllib.parse import urlencode,quote
import pandas as pd,numpy as np,io
base=Path('data/index/coverage');base.mkdir(parents=True,exist_ok=True)
H='https://archive.eso.org/tap_cat/sync'
T='https://exoplanetarchive.ipac.caltech.edu/TAP/sync'
C={'hip8152':(26.209253,-18.401384),'wt813':(326.819295,-40.56763)}
def query(url,sql,name):
    u=url+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=5000,QUERY=sql),quote_via=quote)
    s=document(u,base/(name+'.csv.gz'),lambda b:len(b)>4 and b'<' not in b[:3],gz=True)
    return pd.read_csv(io.BytesIO(s),low_memory=False)
def listtables():
    z=query(H,"SELECT * FROM TAP_SCHEMA.tables WHERE table_name LIKE '%ngts%' OR table_name LIKE '%NGTS%'",'ngts_tables')
    print(z[['table_name','number_rows','publication_date','is_current']].to_string(index=False))
    for s in z.table_name:
        v=query(H,f"SELECT * FROM TAP_SCHEMA.columns WHERE table_name='{s}'",s+'_schema')
        print(s,','.join(v.column_name[:18]),flush=True)
if __name__=='__main__' and 'tables' in sys.argv:listtables()

def check():
    for key,(ra,dec)in C.items():
        for tbl in ['safcat.NGTS_SOURCE_CAT_V2','safcat.NGTS_SOURCE_CATALOGUE_fits_V1','superwasptimeseries','kelttimeseries']:
            try:
                ng=tbl.startswith('safcat')
                a,d=('RA_NGTS','DEC_NGTS') if ng else ('ra','dec')
                sql=f"SELECT TOP 2000 * FROM {tbl} WHERE {a} BETWEEN {ra-.024} AND {ra+.024} AND {d} BETWEEN {dec-.024} AND {dec+.024}"
                z=query(H if ng else T,sql,key+'_'+tbl)
                print(key,tbl,len(z),','.join(z.columns[:6]),flush=True)
            except Exception as ex:print('failed',tbl,str(ex)[:100],flush=True)
if __name__=='__main__' and 'check'in sys.argv:check()
