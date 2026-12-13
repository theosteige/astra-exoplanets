"""Combine one reduction per exposure to confront the sealed forecasts.

All exploratory. No tuning of frequency, phase or velocity amplitude in
the fixed-prediction score. Report a signed diagnostic and weakly varying
model alternatives separately. Null statistics assume relative weights
and uncorrelated errors. Do not assign a planet probability to them.
"""
from rv_harps_fetch import HF,BASE,fits
from rv_dace import *
from scipy.special import stdtr,logsumexp
from scipy.linalg import qr
import warnings
FOLLOW=ROOT/'tests';FOLLOW.mkdir(exist_ok=True)
def from_dace(q,extra=False):
    rows=[]
    for path in sorted(DF.glob('*.csv.gz')):
        tic=int(path.name.split('.')[0])
        if tic not in q.index:continue
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            d=pd.read_csv(path,low_memory=False)
        d=d[(d.rjd>q.loc[tic,'exclude_through_mjd']+.5)&(d.status_public==True)&(d.drs_qc==True)&(d.is_latest_drs==True)&(d.rv_extraction_method=='CCF')].copy()
        if not len(d):continue
        r=q.loc[tic]
        x=(d.ra_deg-r.ra16)*3600.*np.cos(np.deg2rad(r.dec16));y=(d.dec_deg-r.dec16)*3600.
        sep=np.min([np.hypot(x+dt*r.pmra/1000.,y+dt*r.pmdec/1000.) for dt in [16.,0.,-8.]],axis=0)
        if np.any(sep>12.):print('coordinate exception',tic,np.round(np.median(sep),3),flush=True)
        d=d[sep<=12.].copy()
        if not len(d):continue
        s=d.source_product_file_rootname.fillna('')
        d['a']=np.select([s.str.endswith('_POSTDRS_A.fits'),s.str.endswith('_POSTDRS_TELL_CORR_A.fits'),s.str.endswith('_POSTDRS_SKYSUB_A.fits')],[0,1,2],3)
        if extra:d['a']=np.where(d.a==1,-1,d.a)
        d=d.sort_values(['a','rv_err']).drop_duplicates('file_rootname')
        a=pd.DataFrame(dict(tic=tic,t=d.rjd-57000.,v=d.rv,err=d.rv_err,obs=d.file_rootname,source='DACE',instrument=d.instrument_name,
            mask=d.ccf_mask,group=d.ins_mode,fwhm=d.ccf_fwhm,contrast=d.ccf_contrast,bis=d.ccf_bispan,berv=d.cal_berv,
            shk=d.spectro_rhk,halpha=d.spectro_halpha,na=d.spectro_na,exptime=d.texp,run=d.program_code,product=d.source_product_file_rootname,
            target=d.target_catname,version=d.drs_id))
        rows.append(a)
    if rows:return pd.concat(rows,ignore_index=True)
    return pd.DataFrame()
def from_eso(q):
    rows=[]
    for label,folder,match in [('ESPRESSO19',BASE,'*.fits.gz'),('HARPS15',HF,'*.hdr.gz')]:
        for f in sorted(folder.glob('*/'+match)):
            t=int(f.parent.name)
            if t not in q.index:continue
            if label=='ESPRESSO19':
                h=fits.getheader(io.BytesIO(gzip.decompress(f.read_bytes())))
                catg=h.get('ESO PRO CATG')
                if catg not in ('CCF_A','CCF_SKYSUB_A','CCF_TELL_CORR_A'):continue
                key='ESO QC '
                er=h.get(key+'CCF RV ERROR',np.nan)*1000.
                bis=h.get(key+'CCF BIS SPAN',np.nan)*1000.
                vv=h.get(key+'CCF RV',np.nan)*1000.
                ver=h.get('ESO PRO REC1 PIPE ID','')
                typ=h.get('ESO INS MODE','')+('' if catg=='CCF_A' else '_'+catg)
            else:
                b=gzip.decompress(f.read_bytes())
                v=json.loads(f.with_suffix('.gz.json').read_bytes())
                assert sha(b)==v['header_sha256']
                h=fits.Header.fromstring(b.decode(),sep='\n')
                key='ESO DRS '
                er=max(h.get(key+'CCF NOISE',np.nan)*1000.,h.get(key+'DVRMS',np.nan))
                bis=h.get(key+'BIS SPAN',np.nan)*1000.
                vv=h.get(key+'CCF RVC',np.nan)*1000.
                ver=h.get('ESO DRS VERSION','')
                typ=h.get('ESO INS MODE','')
            bjd=h.get(key+'BJD',np.nan)
            if not bjd-2400000.5>q.loc[t,'exclude_through_mjd']:continue
            rows.append(dict(tic=t,t=bjd-2457000.,v=vv,err=er,obs=f.name.split('.fits')[0].split('.hdr')[0],source='ESO',instrument=label,
                mask=h.get(key+'CCF MASK',''),group=typ,fwhm=h.get(key+'CCF FWHM',np.nan)*1000.,contrast=h.get(key+'CCF CONTRAST',np.nan),bis=bis,
                berv=h.get(key+'BERV',np.nan),shk=np.nan,halpha=np.nan,na=np.nan,exptime=h.get('EXPTIME'),run=h.get('ESO OBS PROG ID',''),
                product=str(f),target=h.get('OBJECT',''),version=ver))
    return pd.DataFrame(rows)
def read_inputs(replace=False):
    f=FOLLOW/'native.parquet'
    if not replace and f.exists():return pd.read_parquet(f)
    targets=check()
    d=pd.concat([from_dace(targets),from_eso(targets)],ignore_index=True)
    d['version']=d.version.astype(str)
    d['night']=np.floor(d.t).astype(int)
    d['ins']=d.source+'_'+d.instrument+'_'+d['mask'].fillna('')+'_'+d.group.fillna('')
    d['clean']=d.err.between(.025,10.)&d.v.abs().lt(500000.)&d.fwhm.between(900.,40000.)&d.contrast.between(.2,98.)&d.exptime.between(20.,3600.)
    d.loc[~d.shk.between(-6.5,-2.5),'shk']=np.nan
    d.loc[~d.bis.between(-1500.,1500.),'bis']=np.nan
    d.to_parquet(f,index=False)
    print('native',len(d),d.tic.nunique(),len(d[d.clean]),d.groupby(['source','instrument']).clean.sum().to_dict())
    return d
def nights(d,prefer='DACE'):
    a=d[d.clean].copy()
    if prefer in ['DACEonly','ESOonly']:a=a[a.source==prefer[:-4]].copy()
    keys=['tic','instrument','night']
    a['keep']=(a.source==prefer)
    # Only one reduction per instrument-night. If both have data for
    # one night use all exposures from the preferred processing.
    a=a[a.keep==a.groupby(keys).keep.transform('max')].sort_values('err')
    a=a.drop_duplicates(['tic','instrument','obs']).copy()
    a['err0']=np.sqrt(a.err**2+np.where(a.instrument.str.startswith('ESP'),.25,.45)**2)
    a['w']=a.err0**-2.
    fields=['v','t','berv','bis','contrast','fwhm','shk','halpha','na']
    g=['tic','source','instrument','ins','night']
    keys=[a[k]for k in g]
    w=a[fields].notna().mul(a.w,axis=0).groupby(keys).sum()
    z=a[fields].mul(a.w,axis=0).groupby(keys).sum()/w
    z['count']=a.groupby(g).size();z['scatter']=a.groupby(g).v.std()
    z['err']=np.maximum(np.sqrt(1./w.v),z.scatter.fillna(0.)/np.sqrt(z['count']))
    z=z.reset_index().sort_values(['tic','t'])
    return z[z.err<14.].copy()
def nuisance(d,tic,mode):
    t=d.t.values;x=(t-np.mean(t))/max(1.,np.ptp(t))
    X=[]
    for arm,r in d.groupby('ins'):
        X.append((d.ins==arm).to_numpy(dtype=float))
        if mode=='act' and len(r)>9:
            for field in ['bis','fwhm','contrast','shk','berv']:
                y=r[field];s=mad(y)
                if not s>0 or y.count()<len(r)*.5:continue
                z=(d[field]-np.nanmedian(y))/s
                X.append((d.ins==arm).astype(float).values*z.clip(-5.,5.).fillna(0.).values)
    if mode not in ['flat']:X.append(x)
    if mode in ['curve','act']:X.append(x*x)
    ps=previous(tic)
    if mode!='bare':
        for p in ps:
            if p>3.*np.ptp(t):continue
            for k in range(1,3 if mode in ['harm','act']else 2):
                phi=2.*np.pi*k*(t-np.median(t))/p
                X.extend([-np.sin(phi),np.cos(phi)])
    return np.column_stack(X)
def test(d,forecasts,cloud,mode='main'):
    tic=int(d.tic.iloc[0])
    g=d.reset_index(drop=True)
    X=nuisance(g,tic,mode)
    y=(g.v-g.groupby('ins').v.transform('mean')).values
    t=g.t.values;er=g.err.values
    ans=[]
    for r in forecasts.itertuples():
        # Training jitter, clipped to avoid excessive leverage of one epoch.
        jit=np.clip(r.jitter,.8,12.)
        sw=(er*er+jit*jit)**(-.5)
        if mode=='equal':sw=np.ones(len(t))
        M=X*sw[:,None]
        Q,ix=basis(M)
        nu=len(t)-len(ix)
        if nu<3:continue
        resid=projected(Q,y*sw);ss0=resid@resid
        if not ss0>0:continue
        # Simulations are saved under the original idx, not sorted row number.
        p,u,v=np.vstack(([r.p0,r.a0,r.b0],cloud[r.idx])).T
        w=(t[:,None]-r.tref)*(2.*np.pi/p[None,:])
        vs=-np.sin(w);vc=np.cos(w)
        models=projected(Q,sw[:,None]*(vs*u+vc*v))
        n0=np.sum(models*models,axis=0);z=resid@models
        ss=ss0+n0-2.*z
        score=.5*nu*np.log(ss0/np.maximum(ss,1.e-12*ss0))
        if n0[0]<1.e-8:continue
        coef=z[0]/n0[0]
        se=np.sqrt(max(1.e-12,ss0-z[0]*coef)/(nu-1.)/n0[0])
        cs=coef/se
        f=projected(Q,np.column_stack([vs[:,0],vc[:,0]])*sw[:,None])
        A=np.linalg.lstsq(f,resid,rcond=1.e-8)[0]
        K=np.linalg.norm(A)
        delta=np.angle((A[0]+1j*A[1])/(r.a0+1j*r.b0))/(2.*np.pi)
        # Independent consistency check with explicit nuisance regressions.
        forecast=-r.K0*np.sin(2.*np.pi*(t-r.t0)/r.p0)
        assert np.max(abs(forecast-(vs[:,0]*r.a0+vc[:,0]*r.b0)))<1.e-6
        ans.append(dict(idx=r.idx,tic=tic,variant=mode,n=len(g),ngroups=len(g.ins.unique()),nu=nu,span_new=np.ptp(t),
              predict=score[0],post=logsumexp(score[1:])-np.log(len(score)-1),rms0=np.sqrt(ss0/nu),rms1=np.sqrt(ss[0]/nu),
              mult=coef,mult_se=se,amp=r.K0*coef,se=r.K0*se,z=cs,p_white=stdtr(nu-1,-cs),freeK=K,delta=delta,predicted_rms=np.sqrt(n0[0]/nu),
              n_eso=sum(g.source=='ESO'),n_dace=sum(g.source=='DACE'),base_t=t.min(),last_t=t.max()))
    return ans
def evaluate(a,tag,variants=('main','equal','curve','flat','act','harm')):
    f=pd.read_csv(LOCK/'peaks.csv');prior={k:b for k,b in f.groupby('tic')}
    clouds=np.load(LOCK/'cloud.npy',mmap_mode='r',allow_pickle=False)
    rows=[]
    for tic,g in a.groupby('tic'):
        if len(g)<4 or tic not in prior:continue
        assert g.t.min()>prior[tic].tref.max()
        for mode in variants:rows+=test(g,prior[tic],clouds,mode)
    if not rows:print('no tests');return
    w=pd.DataFrame(rows).merge(f,on=['tic','idx'])
    w['strong']=w.nu>=8
    w.to_parquet(FOLLOW/f'{tag}.parquet',index=False)
    return w
def show(q,n=10):
    x=q[(q.variant=='main')&q.strong]
    print('evaluated',len(x),x.tic.nunique(),sum(x.predict>0),sum(x.predict>4))
    print(x.sort_values('predict',ascending=False).drop_duplicates('tic')[['tic','name','priority','flag','p0','K0','ll','n','nu','predict','post','amp','se','delta','p_white']].head(n).round(4).to_string(index=False))
def run(tag):
    x=read_inputs(True)
    for pref in ['DACE','ESO','DACEonly','ESOonly']:
        a=nights(x,pref)
        a.to_csv(FOLLOW/f'nights_{pref}.csv',index=False)
        print(pref,'nights',len(a),a.tic.nunique(),flush=True)
        v=evaluate(a,tag+'_'+pref)
        if v is not None:show(v,7 if pref=='DACE' else 2)
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else 'test')

