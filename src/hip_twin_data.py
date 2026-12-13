"""Public high-SNR ESPRESSO control spectra for a second-line test.
Download only the selected spectrum for each star. Save compact arrays with provenance.
"""
from hip_template_data import *
from hip_specmatch_data import ST,OUTPUT
from httpdata import guard
from scipy.spatial import cKDTree
ROOT=ST/'twins';ROOT.mkdir(exist_ok=True)
def listed():
    return tap("""SELECT TOP 60000 target_name,s_ra,s_dec,t_min,obs_id,obs_release_date,snr,em_res_power,access_url
     FROM ivoa.ObsCore WHERE instrument_name='ESPRESSO' AND dataproduct_type='spectrum'
     AND snr>100 AND em_res_power>120000 ORDER BY snr DESC""",'high_sn_obs')
def xyz(ra,dec):
    x=np.radians(ra);y=np.radians(dec)
    return np.c_[np.cos(y)*np.cos(x),np.cos(y)*np.sin(x),np.sin(y)]
def choose_set():
    r=listed()
    print('public ESPRESSO spectra',len(r),'min snr',r.snr.min(),flush=True)
    v=pd.read_csv('ref/nasa_ps.dat',usecols='hostname ra dec st_teff st_met st_logg st_vsin sy_vmag'.split())
    x=v.groupby(['hostname'],as_index=False).median(numeric_only=True).dropna(subset=['ra','dec','st_teff']).reset_index(drop=True)
    tree=cKDTree(xyz(x.ra,x.dec))
    sep,i=tree.query(xyz(r.s_ra,r.s_dec))
    sel=sep*206265.<32.
    z=r[sel].reset_index(drop=True).join(x.iloc[i[sel]].reset_index(drop=True))
    z['arcsec']=sep[sel]*206265.
    z=z.drop_duplicates('hostname').query("hostname!='HIP 8152'").copy()
    z['spec_dt']=np.sqrt(((z.st_teff-5613.)/360.)**2+((z.st_met.fillna(-.03)+.15)/.31)**2+
        ((z.st_logg.fillna(4.4)-4.40)/.31)**2+(.12*z.st_vsin.fillna(2.0))**2+(120./z.snr)**2)
    z=z[z.st_logg.fillna(4.4)>4.03].sort_values('spec_dt').reset_index(drop=True)
    z.to_csv(OUTPUT/'twin_options.csv',index=False)
    print('usable hosts',len(z),flush=True)
    print(z[['hostname','target_name','st_teff','st_met','st_logg','snr','spec_dt']].head(28).round(2).to_string())
    return z
if __name__=='__main__' and 'choose' in sys.argv:choose_set()


from httpdata import ses,sha,save
import time,json
def retrieve_one(row):
    j=row.name
    fn=ROOT/f'g{j:02d}.npz'
    if fn.exists():
        info=json.loads(fn.with_suffix('.json').read_text())
        assert info['access']==row.access_url
        return info
    guard()
    url=row.access_url
    assert url.startswith('https://archive.eso.org/datalink/links?')
    data=document(url,fn.with_suffix('.'+url.split('ADP.')[-1].replace(':','_')+'.xml'),lambda v:b'VOTABLE' in v[:512])
    x=parse_single_table(io.BytesIO(data)).to_table().to_pandas()
    assert url.split('ID=')[-1]==x.ID.iloc[0]
    r=x[x.semantics=='#this'].iloc[0]
    assert r.access_url.startswith('https://dataportal.eso.org/dataPortal/file/') and r.content_length<8e7
    resp=ses().get(r.access_url,timeout=(20,135))
    resp.raise_for_status()
    buf=resp.content
    assert len(buf)==int(r.content_length) and buf[:6]==b'SIMPLE'
    with fits.open(io.BytesIO(buf),checksum=True) as f:
        assert all(h.verify_checksum()!=0 and h.verify_datasum()!=0 for h in f)
        h=f[0].header
        assert h.get('SPECSYS')=='BARYCENT' and abs(h['MJD-OBS']-row.t_min)<.02
        d=f[1].data[0]
        z=dict(w=d['WAVE'].astype(float),f=d['FLUX'].astype('f4'),e=d['ERR'].astype('f4'),ok=d['QUAL']==0)
        vel=h.get('ESO QC CCF RV')
        if vel is None:vel=shift(z)
        result=dict(idx=int(j),object=h.get('OBJECT'),star=row.hostname,prog=h.get('PROG_ID'),v=vel,
            ccf=h.get('ESO QC CCF FWHM'),berv=h.get('ESO QC BERV'),resolution=h.get('SPEC_RES'),
            time=time.time(),date=h['DATE-OBS'],access=url,product=r.access_url,sha256=sha(buf),size=len(buf))
        assert np.isfinite(vel)
        stream=io.BytesIO();np.savez_compressed(stream,**z)
        save(fn,stream.getvalue());save(fn.with_suffix('.json'),json.dumps(result,indent=2).encode())
    return result
def download(n=24):
    rows=[]
    for i,r in public_options(n):
        try:
            out=retrieve_one(r);rows.append(out)
            print(i,out['star'],out['object'],out['v'],out['ccf'],flush=True)
        except Exception as exc:
            print(i,type(exc).__name__,str(exc)[:120],flush=True)
    pd.DataFrame(rows).to_csv(OUTPUT/'twins_fetched.csv',index=False)
def shift(d):
    from hip_spec_static import master,VO,C
    from scipy.signal import correlate,correlation_lags
    from scipy.ndimage import gaussian_filter1d
    a=master()
    q=(a['w']>5050.)&(a['w']<5780.)
    w=a['w'][q]
    y=np.interp(w,d['w'],d['f'])
    ok=(y>0.)&np.isfinite(y)&(y<np.nanmedian(y)*3)
    y=np.interp(w,w[ok],y[ok])
    y=y/gaussian_filter1d(y,171.)-1.
    x=a['f'][q]
    cc=correlate(y,x,method='fft')/np.linalg.norm(y)/np.linalg.norm(x)
    j=cc.argmax()
    assert cc[j]>.68,cc[j]
    l,m,r=cc[j-1:j+2]
    return VO+(correlation_lags(len(y),len(x))[j]+.5*(l-r)/(l-2*m+r))*a['step']
def public_options(n):
    # Some very high-SNR entries are coadds of a visit and lack CCF headers.
    # Prefer an individual spectrum with CCF products if available.
    x=listed()
    x=x[x.obs_release_date<'2026-12-13'].copy()
    for i,r in pd.read_csv(OUTPUT/'twin_options.csv').head(n).iterrows():
        fn=ROOT/f'g{i:02d}.npz'
        if fn.exists():
            d=json.loads(fn.with_suffix('.json').read_text())
            r.access_url=d['access']
            yield i,r
            continue
        z=x[x.target_name==r.target_name].copy()
        if not len(z):continue
        sep=np.linalg.norm(xyz(z.s_ra,z.s_dec)-xyz(r.ra,r.dec),axis=1)*206265.
        z=z[sep<32.]
        if not len(z):continue
        best=z.iloc[0]
        r.access_url=best.access_url;r.t_min=best.t_min
        yield i,r
if __name__=='__main__' and 'get' in sys.argv:download()

