"""Obtain public radial velocity catalogues for independent orbital constraints."""
from httpdata import *
from urllib.parse import quote
import io,pandas as pd,numpy as np
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
ESO='https://archive.eso.org/tap_cat/sync'
RV=Path('data/rv')
def harps():
    cols='adp_dpid,progid,ins_mode,tel_object,tel_targ_alpha,tel_targ_delta,mjd_obs,exptime,drs_bjd,drs_version_number,drs_snr,drs_berv,drs_mask,drs_ccf_rvc,drs_dvrms,drs_ccf_contrast,drs_ccf_fwhm,drs_ccf_noise,drs_bis_span,drs_drift_noise,drs_drift_rv_used,main_id_simbad,sp_type_simbad,main_type_simbad,ra_simbad,dec_simbad,plx_simbad,pmra_simbad,pmdec_simbad,Vmag_simbad,Kmag_simbad'
    names=['full'] if not (RV/'harps_short').exists() else ['mjd_obs<54000']+[f'mjd_obs>={i} AND mjd_obs<{i+1000}' for i in range(54000,61000,1000)]
    out=[]
    for n in names:
        q=f'SELECT {cols} FROM safcat.HARPS_RVCAT_V1'
        if n!='full':q+=' WHERE '+n
        u=ESO+'?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&MAXREC=310000&QUERY='+quote(q)
        f=RV/('harps_'+n.replace(' ','_')+'.csv.gz')
        b=document(u,f,lambda x:x.startswith(b'adp_dpid'),gz=True)
        t=pd.read_csv(io.BytesIO(b),low_memory=False)
        print(n,t.shape,t.main_id_simbad.nunique(),flush=True)
        if n=='full' and len(t)<289843:
            (RV/'harps_short').touch()
            return harps()
        out.append(t)
    t=pd.concat(out,ignore_index=True)
    print(len(t),t.adp_dpid.nunique(),t.main_id_simbad.nunique(),t.drs_ccf_rvc.count())
    t.to_parquet(RV/'harps.parquet',compression='zstd',index=False)
def viz(name,cat,options=''):
    u=VIZ+'-source='+cat+'&-out.max=unlimited&-out.all'+options
    b=document(u,RV/(name+'.tsv.gz'),lambda x:b'#Column' in x,gz=True)
    df=pd.read_csv(io.BytesIO(b),sep='\t',comment='#',skip_blank_lines=True,dtype=str)
    df.columns=[s.strip() for s in df.columns]
    df=df.iloc[2:].reset_index(drop=True)
    for c in df:
        s=df[c].str.strip().replace('',np.nan)
        val=pd.to_numeric(s,errors='coerce')
        df[c]=val if val.notna().sum()==s.notna().sum() else s
    df.to_parquet(RV/(name+'.parquet'),compression='zstd',index=False)
    print(name,len(df),df.columns.to_list()[:13],flush=True)
    return df
if __name__=='__main__':
    if sys.argv[1]=='cls':
        print(parallel(lambda n:viz('cls'+str(n),'J/ApJS/255/8/table'+str(n)),[2,6,3,4,5,7],2))
    if sys.argv[1]=='harps':harps()
