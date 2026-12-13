"""Two-slit UVES difference spectrum. Tests four *fixed* velocity paths.
Absolute RV information is not retained. Relative positions use the actual
host lines within each epoch. Primary test covers 4800-6800 Angstrom.
"""
from hip_blend_checks import *
from scipy.optimize import minimize_scalar
from scipy.interpolate import interp1d
from astropy.time import Time
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.constants import c as lightspeed
from astropy import units as unit
from scipy.ndimage import median_filter
UD=DV/'uves'
UD.mkdir(exist_ok=True)
def dates():
    rows=[]
    for p in sorted(ESODIR.glob('UVES_*_s1d.fits')):
        h=fits.getheader(p)
        t=Time(h['MJD-OBS']+h['EXPTIME']/172800.,format='mjd',scale='utc')
        n=SkyCoord(h['RA'],h['DEC'],unit='deg').cartesian.xyz
        bt=t.tdb.jd-2457000.+(get_body_barycentric('earth',t).xyz@n/lightspeed).to_value(unit.day)
        rows.append(dict(fname=str(p),t=bt,berv=h['ESO QC VRAD BARYCOR'],res=h['SPEC_RES'],slit=h['ESO INS SLIT3 WID'],snr=h['SNR']))
    return pd.DataFrame(rows)
def paths(t):
    return {n:g-k*np.sin((t-E)*(2.*np.pi/(f*P))) for n,g,k,f in [('two',-40.,26.,2.),('counter',-40.,-26.,2.),('alt',-39.,24.,2.),('one',24.,-84.,1.)]}
def uves(obs,wave_air):
    with fits.open(obs.fname) as hd:
        d=hd[1].data[0]
        w=d['WAVE'].astype(float);f=d['FLUX'].astype(float);er=d['ERR'].astype(float)
    # UVES tabulation is in air, topocentric. Work relative to the ESPRESSO
    # barycentric WAVE_AIR column. The registration test below checks this.
    assert np.all(np.diff(w)>0)
    w*=1.+obs.berv/(C/1000.)
    w[~np.isfinite(w)]=np.nan
    y,e=normflux(f,er,n=243)
    good=np.isfinite(w+y+e)
    bad=binary_dilation(~good|(np.r_[np.diff(w),0.]>.1),iterations=18)
    r=CubicSpline(w,y,extrapolate=False)
    yy=r(wave_air)
    ix=np.searchsorted(w,wave_air).clip(1,len(w)-1)
    keep=~(bad[ix-1]|bad[ix])&np.isfinite(yy)
    sig=np.where(keep,e[ix],np.inf)
    return np.where(keep,yy,0.),sig
@lru_cache(None)
def prepare():
    v,w,err,dv=impl.arrays()
    with fits.open(ESODIR/'ESPRESSO_16_s1d.fits') as hd:
        air=hd[1].data[0]['WAVE_AIR'].astype(float)
    lo,hi=np.searchsorted(v,[4800.,6800.])
    sec=slice(lo-800,hi+800)
    y=[]
    for f,e in zip(w,err):y.append(normflux(f[sec],e[sec])[0])
    R=np.median(np.stack(y),axis=0)
    ia=np.arange(lo-800,hi+800,2)
    d=dates();obs=[]
    for o in d.itertuples():obs.append(uves(o,air[ia]))
    arr=np.stack(obs)
    return ia,v[ia],R[::2],arr[:,0,:],arr[:,1,:],d
@lru_cache(None)
def stencil(label):
    ia,w,R,y,err,d=prepare()
    _,a,meta=reference(label,w)
    sm=np.sqrt((C/107200.)**2-(C/140000.)**2)/2.355/(2.*VPIX*1.e3)
    y=gaussian_filter1d(a,sm)
    return y,CubicSpline(np.arange(len(y),dtype=float),y)
def local_match(y,err,R,x,keep):
    # Shift each host profile onto a common grid, fitting a local continuum,
    # a depth change and a first order line-width perturbation.
    sig=np.maximum(err,.002)
    mask=keep&np.isfinite(y+R+sig)
    if mask.sum()<85:return None
    j=np.arange(len(y));w=1./sig[mask]
    T=np.c_[np.ones(len(R)),x,R,R*x,np.gradient(np.gradient(R))]
    c=T[mask]*w[:,None]
    p=np.linalg.pinv(c)
    cs=CubicSpline(j,y)
    def score(v):
        r=cs(j[mask]+v/(2.*VPIX))*w
        res=r-c@(p@r)
        return res@res
    fit=minimize_scalar(score,bounds=(-2.10,2.10),method='bounded',options={'xatol':1.e-4})
    return cs(j+fit.x/(2.*VPIX)),fit.x
def blocks(injection=None,N=1024,cuts=True):
    ia,w,ref,obs,err,d=prepare()
    ref=gaussian_filter1d(ref,.77)
    avoid=inrange(w,LINES+ATM)
    ok=np.isfinite(err).all(0)&(w>=4800.)&(w<=6800.)&~avoid
    ok=~binary_dilation(~ok,iterations=6)
    if injection is not None:
        label,v,ppm=injection
        _,z=stencil(label)
        template=z(np.arange(len(w))[None,:]-v[:,None]/(2.*VPIX))
        obs=(obs+ppm*1.e-6*template)/(1.+ppm*1.e-6)
    rows=[];blocks=[]
    for j in range(400,len(w)-400,N):
        ix=slice(j,min(j+N,len(w)-400))
        rv=ref[ix];i=np.arange(j,ix.stop);x=np.linspace(-1.,1.,len(i))
        keep=ok[ix].copy();keep[:8]=False;keep[-8:]=False
        if keep.sum()<105:continue
        q=[local_match(y[ix],u[ix],rv,x,keep) for y,u in zip(obs,err)]
        if any(z is None for z in q):continue
        (y0,v0),(y1,v1)=q
        if max(abs(v0),abs(v1))>1.95:continue
        y=y0-y1
        g=np.gradient(rv);h=np.gradient(g)
        X=np.c_[np.ones(len(x)),x,x*x,rv,x*rv,x*x*rv,g,x*g,h,x*h,np.gradient(h)]
        sigma=np.sqrt((err[:,ix]**2).sum(0))
        initial_n=keep.sum()
        for it in range(3 if cuts else 1):
            m=np.where(keep,1./sigma,0.)
            B=np.linalg.qr(X*m[:,None],mode='reduced')[0]
            res=blockproj(y*m,B)
            scale=fwidth(res[keep])
            if it<2 and cuts:
                keep&=~binary_dilation(abs(res)>4.6*max(1.,scale),iterations=4)
                if keep.sum()<85:break
        if keep.sum()<85 or scale>2.4:continue
        scale=max(1.,scale)
        obs_res=res/scale
        blocks.append((i,obs_res,B,m/scale))
        rows.append(dict(w=w[ix].mean(),v0=v0,v1=v1,n=int(keep.sum()),scale=scale,initial=int(initial_n),chi=obs_res@obs_res/keep.sum()))
    return blocks,pd.DataFrame(rows)
def evaluate(obj,label,v,offsets=None):
    if offsets is None:offsets=np.array([0.])
    a,cs=stencil(label)
    u=(offsets[:,None]+v[None,:])/(2.*VPIX)
    dot=np.zeros((len(obj),len(offsets)));norm=dot.copy()
    for j,(i,y,X,m) in enumerate(obj):
        # Interpolated trial spectra. Grid is approximately 1 km/s per step.
        t=np.zeros((len(offsets),len(i)))
        for k,sign in [(0,1.),(1,-1.)]:
            vv=i[None,:]-u[:,k,None];r=np.floor(vv).astype(int);f=vv-r
            t+=sign*((1.-f)*a[r]+f*a[r+1])
        g=blockproj(t*m,X)
        dot[j]=g@y;norm[j]=np.einsum('ij,ij->i',g,g)
    den=norm.sum(0);z=dot.sum(0)/np.sqrt(den)
    return pd.DataFrame(dict(dv=offsets,z=z,ppm=z/np.sqrt(den)*1e6,sig=1e6/np.sqrt(den),order=np.linalg.norm(dot,axis=0)/np.sqrt(den))),dot,norm
def run(tags):
    ia,w,ref,obs,err,d=prepare()
    tr=paths(d.t.values)
    print(d.to_string(index=False),tr,flush=True)
    d.to_csv(UD/'dates.csv',index=False)
    b,t=blocks();t.to_csv(UD/'align.csv',index=False)
    print('matching n',t.n.sum(),'median',t[['v0','v1','scale','chi']].median().to_dict(),flush=True)
    assert abs(t[['v0','v1']].median()).max()<1.5 and t.n.sum()>45000
    results=[];inject=[]
    for label in tags:
        for key,v in tr.items():
            g,dot,norm=evaluate(b,label,v,np.arange(-115.,116.,1.))
            g.to_csv(UD/('ccf_'+label+'_'+key+'.csv'),index=False)
            mask=abs(g.dv)>8.
            r=g[g.dv==0].iloc[0]
            if label=='GJ887':pd.DataFrame(dict(w=t.w,dot=dot[:,115],norm2=norm[:,115])).to_csv(UD/('orders_'+key+'.csv'),index=False)
            results.append(dict(template=label,path=key,z=r.z,ppm=r.ppm,formal=r.sig,sig_order=r.order*r.sig,scatter=fwidth(g.z.values[mask]),
                                high=g.z[mask].max(),low=g.z[mask].min(),fraction=(g.z[mask]>=r.z).mean()))
            if key in ('two','counter'):
                for pp in (160,800,2500):
                    bb,tt=blocks((label,v,pp))
                    a=evaluate(bb,label,v)[0].iloc[0]
                    inject.append(dict(template=label,path=key,requested=pp,retained=tt.n.sum(),ppm=a.ppm,formal=a.sig,z=a.z,slope=(a.ppm-r.ppm)/pp))
        print(label,'two,counter,alt,one',np.round([r['z'] for r in results[-4:]],2),flush=True)
    z=pd.DataFrame(results);z.to_csv(DV/'uves_spectra.csv',index=False)
    y=pd.DataFrame(inject);y.to_csv(DV/'uves_inject.csv',index=False)
    print(z[z.path=='two'].round(2).to_string(index=False),flush=True)
    print(y.groupby('template').slope.agg(['min','median','max']).round(3).to_string(),flush=True)
if __name__=='__main__':run(sys.argv[1:] or ['GJ887','HD20794','HD22496','GJ699'])

