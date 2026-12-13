"""Track S97, S107, S108 pointing losses using comparison stars only.
The control SAP values include excursions masked by 128. We do not count
these as astrophysical observations, they are engineering diagnostics.
"""
from hip_ffi_sky import *
from hip_control_more import fast_lc,CT,COUT,HIP
from scipy.ndimage import median_filter
from scipy.stats import spearmanr
@lru_cache(None)
def lab():
    return pd.read_csv(COUT/'fast.csv')
def controls(sec):
    target=fast_lc(sec)
    paths=sorted((CT/str(sec)).glob('*.npz'))
    meta=lab().query('sector==@sec').set_index('tic')
    cad=target['CADENCENO'];t=target['TIME']
    keep=np.isfinite(t)&(abs(t-CEN[sec])<1.1)
    ids=np.flatnonzero(keep)
    x=t[keep]-CEN[sec]
    rows=[];allz=[];ally=[];allx=[];allb=[]
    for f in paths:
        tic=int(f.stem)
        m=meta.loc[tic]
        assert m.match and tic!=HIP
        with np.load(f) as h:
            j=np.searchsorted(h['CADENCENO'],cad[keep])
            assert np.array_equal(h['CADENCENO'][j],cad[keep])
            w=h['SAP_FLUX'][j].astype(float);px=h['POS_CORR1'][j].astype(float)
            py=h['POS_CORR2'][j].astype(float);q=h['QUALITY'][j].astype(int)
        ok=np.isfinite(w)&(w>0.)&(q&~(128|4096|64|512|1024|32|32768)==0)
        if ok.mean()<.78:continue
        y=w/np.nanmedian(w[ok])-1.
        # A 0.5 hour robust rolling estimate of the local baseline identifies
        # the largest rapid losses without correlating to the candidate shape.
        fill=np.interp(x,x[ok],y[ok])
        base=median_filter(fill,91,mode='nearest')
        z=1.e6*(y-base)/(1.+base)
        z[~ok]=np.nan
        scatter=robust(z)
        if not np.isfinite(scatter) or scatter<15.:continue
        ally.append(z);allz.append(z/scatter);allx.append(px);allb.append(py)
        rows.append((tic,m.tmag,m.sep,scatter))
    props=pd.DataFrame(rows,columns=['tic','tmag','sep','sigma'])
    vals=np.array(ally);z=np.array(allz)
    gx=np.array(allx);gy=np.array(allb)
    good=props.tmag.to_numpy()<11.
    assert good.sum()>8
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        r=pd.DataFrame(dict(t=t[keep],x=x,hr=x*24.,cad=cad[keep],
            quality=target['QUALITY'][keep],valid=np.isfinite(z).sum(0),median_z=np.nanmedian(z,axis=0),
            median_ppm=np.nanmedian(vals,0),bright_z=np.nanmedian(z[good],0),
            bright_ppm=np.nanmedian(vals[good],0),q25=np.nanpercentile(vals,25,axis=0),q75=np.nanpercentile(vals,75,axis=0),
            drop=(z<-3).sum(0),loss1=(vals<-10000.).sum(0),px=np.nanmedian(gx,0),py=np.nanmedian(gy,0)))
    props.to_csv(D/f'pointing_{sec}_stars.csv',index=False)
    r.to_parquet(D/f'pointing_{sec}_20s.parquet',index=False)
    return r,props
def combine(sec):
    r,stars=controls(sec)
    a=pd.read_parquet(D/f'ffi_{sec}_column.parquet')
    b=pd.read_parquet(D/f'ffi_{sec}_simple.parquet')
    assert np.all(a.frame==b.frame)
    for col in ['raw20','raw25','pld20']:a[col]=b[col]
    a['h']=(a.t-CEN[sec])*24.
    j=((r.t.to_numpy()[:,None]-np.array([.5,-.5])[None,:]*200./86400.))
    ix=abs(a.h)<20.
    a=a[ix].copy()
    for k in ['raw20','pld20','raw25','pld25','mom25']:
        m=median_filter(a[k].to_numpy(),size=11,mode='nearest')
        a['exc_'+k]=1.e6*(a[k]/m-1.)
    t=r.t.to_numpy();rows=[]
    for u in a.itertuples():
        l,h=np.searchsorted(t,u.t+np.array([-100.,100.])/86400.)
        v=r.iloc[l:h]
        if len(v)<7:continue
        rows.append(dict(sec=sec,frame=u.frame,n=len(v),q128=sum(v.quality&128>0),q4096=sum(v.quality&4096>0),
            peers=len(stars),active=v.valid.min(),drops=v['drop'].max(),peak1=v.loss1.max(),
            mean_ppm=v.median_ppm.mean(),min_ppm=v.median_ppm.min(),min_z=v.median_z.min(),bright_ppm=v.bright_ppm.mean(),
            min_bright=v.bright_z.min(),max_bright=v.bright_z.max(),m_q1=v.q25.mean(),px=v.px.mean(),py=v.py.mean()))
    x=pd.DataFrame(rows)
    a=a.merge(x)
    a.to_parquet(D/f'control_join_{sec}.parquet',index=False)
    print('Sector',sec,len(stars),'bright',sum(stars.tmag<11.),'matchn',a.n.value_counts().to_dict(),flush=True)
    fit=a[abs(a.h)<6.]
    k=['h','frame','q128','q4096','motion_distance','exc_raw20','exc_pld25','drops','mean_ppm','min_ppm','min_z','bright_ppm','min_bright']
    print(fit.nsmallest(6,'exc_raw20')[k].round(2).to_string(index=False),flush=True)
    print('worst controls')
    print(fit.nsmallest(4,'min_z')[k].round(2).to_string(index=False),flush=True)
    return a
if __name__=='__main__':
    tables=[combine(s)for s in [97,107,108]]
    d=pd.concat(tables,ignore_index=True)
    fields=['sec','frame','t','h','q128','q4096','n','peers','active','motion_distance','sky','exc_raw20','exc_pld25','drops','peak1','mean_ppm','min_ppm','min_z','bright_ppm','min_bright']
    d[fields].to_csv(D/'pointing_controls.csv',index=False)
    print(d.groupby('sec').agg({'peers':'max','n':'median','min_z':'min','mean_ppm':'min'}))
