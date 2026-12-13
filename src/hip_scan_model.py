"""What an unresolved *stationary* contaminant could do to Gaia astrometry.
Sensitivity experiment only. No calibration for actual IDU, rejection, gating,
PSF, focal plane geometry or the real list of selected astrometric CCDs.
"""
from hip_imaging import *
from scipy.optimize import lsq_linear
from scipy.special import expit
from scipy.stats import ncx2
def banddata():
    v=document('https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=GAIA/GAIA3.G',SP/'gaia3.xml',lambda b:b'VOTABLE' in b and b'Wavelength' in b)
    tab=parse_single_table(io.BytesIO(v)).to_table()
    wave=np.asarray(tab['Wavelength'])
    d=pd.read_csv(PC/'photons.csv')
    out=[]
    for t,g in d.groupby('teff'):
        with fits.open(SP/f'phoenixm00_{int(t)}.fits') as hh:
            x=hh[1].data
            w=x['WAVELENGTH'].astype(float)
            sel=(w>=wave[0])&(w<=wave[-1])
            w=w[sel];fl=np.interp(w,wave,np.asanyarray(tab['Transmission']))*w
            for j,a in g.iterrows():
                val=np.trapezoid(fl*x['g'+str(int(a.logg*10.))][sel].astype(float),w)
                out.append([j,val])
    d['Gapp']=pd.Series(dict(out))
    ref=d[(d.teff==5600)&(d.logg==4.5)].iloc[0]
    d['d_G']=-2.5*np.log10((d.Gapp/d['T'])/(ref.Gapp/ref['T']))
    d[['teff','logg','Gapp','d_G']].to_csv(PC/'gaia_colors.csv',index=False)
    return d
def scans():
    q=pd.read_csv(PC.parent/'sky/gaia_wings.csv').query("type=='bright'").drop_duplicates('group').sort_values('time_approx')
    t=Time(q.time_approx.to_numpy()+2457000,format='jd',scale='tdb')
    a=source();x=t.tcb.jyear-a.ref_epoch
    pos=centers(t)*1000.
    par=(pos-x[:,None]*np.array([a.pmra,a.pmdec]))/a.parallax
    theta=np.deg2rad(q.pa.to_numpy());direction=np.stack([np.sin(theta),np.cos(theta)],axis=1)
    X=np.c_[direction,direction*x[:,None],(direction*par).sum(1)]
    aa=pd.read_csv('data/gaia/hip_ex_all_source_astrometry.csv.gz').iloc[0]
    ks=np.arange(1,5)
    strength=np.array([aa['scan_direction_strength_k'+str(i)] for i in ks])
    means=np.deg2rad([aa['scan_direction_mean_k'+str(i)] for i in ks])
    moment=strength*np.exp(1j*ks*means)
    V=np.exp(1j*ks[:,None]*theta)
    # A smooth reweighting of the 83 scans using the published k=1..4
    # moments. This is not a reconstruction of the missing scan list.
    n=int(aa.astrometric_matched_transits);N=len(q)
    B=np.vstack([np.ones(N),V.real,V.imag]);expect=n*np.r_[1.,moment.real,moment.imag]
    w=lsq_linear(np.vstack([B,np.eye(N)*.05]),np.r_[expect,np.full(N,n/N*.05)],bounds=(0.,1.)).x
    print('scan n',N,'selected',n,'weights',w.sum(),'max discrepancy',np.max(abs(V@w/w.sum()-moment)),flush=True)
    tab=pd.DataFrame(dict(btjd=q.time_approx,pa=q.pa,ea=pos[:,0],no=pos[:,1],wt=w))
    tab.to_csv(PC/'illustrative_scans.csv',index=False)
    return pos,direction,X,w
def hypothesize(e,ins,ns=120,seed=845):
    # Sample the component of allowed area nearest the Gemini pointing.
    # Additional untested locations may be outside speckle sensitivity.
    rng=np.random.default_rng(seed);m=ns*12
    lo=e.loc['g',['east','north']].to_numpy(float)
    rad=min(*[ins[k] for k in ['g832','g562']],1.17)
    angle=rng.uniform(0,2*np.pi,m)
    pts=lo+np.sqrt(rng.random(m))[:,None]*rad*np.stack([np.cos(angle),np.sin(angle)],axis=1)
    mask=np.ones(m,bool)
    for b in BANDS:
        z=e.loc[b[0],['east','north']].to_numpy(float)
        r=np.linalg.norm(z-pts,axis=1)
        mask&=(r<ins[b])|(r>curve(b)[-1,0])
    return pts[mask][:ns]
def measurement(pa,pc,flux,sa,sc):
    # Single elliptical Gaussian profile fit on two blended equal-width
    # Gaussian images, with free amplitude and position and white pixel noise.
    # Center = barycentre of template overlap values; solve for dominant peak.
    z=.25*((pa/sa)**2+(pc/sc)**2)
    frac=flux/(1.+flux)
    for _ in range(16):
        frac=expit(np.log(flux)+(2*frac-1)*z)
    return frac*pa
def experiment():
    phot=banddata()
    e=pd.read_csv(PC/'epochs.csv').set_index('key')
    r0=e.loc['s108',['e_gaia','n_gaia']].to_numpy(float)
    pos,n,X,w=scans()
    random=np.random.default_rng(82399)
    masks=[np.ones(len(X)),w]+[random.permutation(np.r_[np.ones(56),np.zeros(len(X)-56)]) for _ in range(20)]
    masks=np.array(masks);normal=np.linalg.inv(np.einsum('ni,an,nj->aij',X,masks,X))
    L=np.einsum('aij,nj,an->ain',normal,X,masks)
    assert np.max(np.abs(L@X-np.eye(5)))<1.e-7
    formal=source().parallax_error/np.sqrt(normal[1,4,4])
    print('formal uncertainty scale, mas per visit',formal,flush=True)
    eso=pd.read_csv(PC.parent/'spectra/sky_meta.csv')
    loc=e.loc[['ESO'+str(k) for k in eso.idx],['east','north']].to_numpy()
    seeing=eso.seeing.to_numpy()
    def through(r,off=.0):
        # Unit circular fiber, Gaussian PSF. Incidence relative to a host at
        # displacement off arcsec from center (adverse direction).
        sig=seeing/2.355
        return ncx2.cdf((.5/sig)**2,2,((r+off)/sig)**2)/ncx2.cdf((.5/sig)**2,2,(off/sig)**2)
    rows=[];fiber=[]
    for f in [.00081,.0016,.0025,.005,.01,.02,.05,.08,.1]:
        for temp in [2400,2600,3000,3200,3600,4000,4400,5600,7000,9000]:
            col=phot[(phot.teff==temp)&(phot.logg==(5. if temp<4e3 else 4.5))].iloc[0]
            rel=f/(1.-f)
            g=rel*10.**(-.4*col.d_G)
            for loss in [0.,1.]:
                points=hypothesize(e,annuli(f,col,loss))
                if len(points)<4:continue
                pars=dict(f=f,teff=temp,loss=loss,g_ratio=g,nloc=len(points))
                dist=np.linalg.norm(points[:,None,:]-loc[None,:,:],axis=2)
                for centering in [0.,.10]:
                    ret=through(dist,centering)
                    out=dict(**pars,bias=centering,through05=np.quantile(ret,.05),through50=np.median(ret),through95=np.quantile(ret,.95),
                              sep95=np.quantile(dist,.95),sepmax=np.max(dist))
                    for band in ['blue','green','red']:
                        r=rel*10.**(-.4*col['d_'+band])*ret
                        for q,pr in zip(np.quantile(1.e6*r/(1.+r),[.05,.50,.95]),[5,50,95]):out[band+str(pr)]=q
                    fiber.append(out)
                dis=(points[:,None,:]+r0)*1.e3-pos[None,:,:]
                along=(dis*n).sum(2)
                across=dis[:,:,0]*n[:,1]-dis[:,:,1]*n[:,0]
                for al,ac in [(90,260),(103,310),(135,430),(103,np.inf)]:
                    y=measurement(along,across,g,al/2.355,ac/2.355)
                    coef=L@y.T
                    diff=y.T-X@coef
                    rms=np.sqrt((masks[:,:,None]*diff**2).sum(1)/masks.sum(1)[:,None])
                    # HG motion bias assumes no Hipparcos bias in 1991 and
                    # Gaia position receiving the fitted displacement.
                    bias=np.linalg.norm(coef[:,2:4]-coef[:,:2]/26.25,axis=1)
                    vals=dict(**pars,al=al,ac=ac,approx_sigma=formal)
                    for lab,v in [('rms',rms),('bias',bias),('absplx',abs(coef[:,4]))]:
                        vals[lab+'_all']=np.median(v[0])
                        vals[lab+'_weighted']=np.median(v[1])
                        for p in [1,5,50,95]:vals[lab+'_p'+str(p)]=np.percentile(v[2:],p)
                    rows.append(vals)
    results=pd.DataFrame(rows);results.to_csv(PC/'scan_bias.csv',index=False)
    fb=pd.DataFrame(fiber);fb.to_csv(PC/'fiber.csv',index=False)
    print(results.query('loss==0 and f==.08 and al==103 and ac==310')[['teff','g_ratio','rms_all','rms_weighted','rms_p5','rms_p95','bias_weighted']].round(4).to_string(index=False))
    print(fb.query('f==.08 and loss==0 and bias==.10')[['teff','through05','through50','green5','green50','red5','red50']].round(3).to_string(index=False))
if __name__=='__main__':experiment()

