"""Ground-based controls for WT 813. Comparisons are post-primary tests."""
from tic197_ground_data import *
def neighbors():
    ra,dec=C['wt813']
    sql=f"SELECT TOP 4800 SOURCE_ID,RA_NGTS,DEC_NGTS,NGTS_MAG,FLUX_MEAN,FLUX_RMS,CCDX,CCDY,NPTS_TOTAL,GAIA_DR2_ID,TWOMASS_ID FROM safcat.NGTS_SOURCE_CAT_V2 WHERE RA_NGTS BETWEEN {ra-1.5} AND {ra+1.5} AND DEC_NGTS BETWEEN {dec-1.05} AND {dec+1.05} AND NGTS_MAG BETWEEN 8 AND 13.7"
    z=query(H,sql,'wt813_ngts_comparison')
    z=z[z.NPTS_TOTAL==223293].copy()
    assert sum(z.SOURCE_ID==NG)==1
    z['frac_rms']=z.FLUX_RMS/z.FLUX_MEAN
    z['sep']=np.hypot((z.RA_NGTS-ra)*.76,z.DEC_NGTS-dec)*60.
    z=z.sort_values('sep')
    return z
def report():
    z=neighbors()
    print(z[['SOURCE_ID','NGTS_MAG','FLUX_MEAN','frac_rms','CCDX','CCDY','sep']].head(6).round(3).to_string(index=False))
    print(z.groupby(pd.cut(z.NGTS_MAG,[8,10,11,11.5,12,12.5,13,14])).frac_rms.agg(['size','median','min']))
    print(len(z))
if __name__=='__main__' and 'report'in sys.argv:report()

def sample(n=80):
    z=neighbors()
    h=z[z.NGTS_MAG.between(10.,12.45)&z.frac_rms.between(.01,.043)&(z.sep>1.)].copy()
    h['score']=np.hypot(h.sep/40.,(h.NGTS_MAG-11.216)/1.25)
    v=h.nsmallest(n,'score').copy()
    v['type']='control'
    others=ngcat().copy()
    others=others[others.SOURCE_ID!=NG]
    others['type']='field'
    w=pd.concat([v,others],ignore_index=True)
    assert len(w.SOURCE_ID.unique())==len(w)
    return w
def fetchblock(srcs,tag,interval=(2457629,2457669)):
    assert all(s.replace('.','').replace('-','').isalnum() for s in srcs)
    source=','.join("'"+s+"'" for s in srcs)
    times=' OR '.join(f"(HJD>={m} AND HJD<{m+1})" for m in interval)
    sql=f"SELECT SOURCE_ID,HJD,SYSFLUX,FLUX_ERR,FLAG FROM safcat.NGTS_LC_V2 WHERE SOURCE_ID IN ({source}) AND ({times})"
    url=H+'?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=120000,QUERY=sql),quote_via=quote)
    f=R/(tag+'_'+sha(sql.encode())[:10]+'.csv.gz')
    h=document(url,f,lambda b:b.startswith(b'SOURCE_ID') and b'<html' not in b[:100],gz=True)
    d=pd.read_csv(io.BytesIO(h))
    assert d.SOURCE_ID.isin(srcs).all() and len(d)<120000
    return d
def blocks(n=80,step=10):
    sample1=sample(n)
    L=sample1.SOURCE_ID.tolist()
    sample1.to_csv(D/'ngts_comparison.csv',index=False)
    allb=[];st=time.monotonic()
    for k in range(0,len(L),step):
        srcs=L[k:k+step]
        v=fetchblock(srcs,'cmp')
        print('cmp',k,len(v),v.SOURCE_ID.nunique(),v.HJD.min(),round(time.monotonic()-st,2),flush=True)
        allb.append(v)
    r=pd.concat(allb,ignore_index=True)
    r.to_parquet(R/'ngts_comparison.parquet',index=False,compression='zstd')
if __name__=='__main__' and 'controls'in sys.argv:blocks()

