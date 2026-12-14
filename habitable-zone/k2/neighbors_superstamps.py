"""Gaia DR3 positions and magnitudes for preliminary K2 dilution checks."""
import csv
import json
import io
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree
from acquire import sha
from audit_superstamps import OUT
from nearby_catalog import sph,pin


def assigned():
    x=pd.read_csv(OUT/'verified.csv',dtype={'tid':str,'Gaia':str})
    x=x[x.eligible_file&~x.extra].copy()
    y=pd.read_csv(OUT/'tic.csv',dtype={'GAIA':str,'ID':str})
    a=x.merge(y,left_on='tid',right_on='ID',suffixes=('','_tic'),validate='one_to_one')
    assert len(a)==123
    return a


def pull(a):
    # Only static astrometry and broad-band colors from the public source table.
    key='https://gea.esac.esa.int/tap-server/tap/sync'
    rows=[];log=[]
    for j in range(0,len(a),36):
        h=a.iloc[j:j+36]
        r=' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x.ra:.9f},{x.dec:.9f},0.0090))"for x in h.itertuples())
        q='SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE '+r
        b=requests.post(key,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=(15,45))
        b.raise_for_status()
        assert b.content.startswith(b'source_id,')
        data=pd.read_csv(io.BytesIO(b.content),dtype={'source_id':str})
        assert set(h.Gaia)<=set(data.source_id)
        log.append(dict(url=key,query=q,sha256=sha(b.content),records=len(data)))
        rows.append(data)
        print('Gaia',len(h),len(data),flush=True)
    z=pd.concat(rows,ignore_index=True).drop_duplicates('source_id').sort_values('source_id')
    pin(OUT/'neighbors.csv',z.to_csv(index=False,float_format='%.15g',lineterminator='\n').encode())
    pin(OUT/'neighbor_sources.json',(json.dumps(log,indent=2)+'\n').encode())


if __name__=='__main__':pull(assigned())
