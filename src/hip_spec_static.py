"""Velocity-separated stellar-line diagnostic in the coadded ESPRESSO spectrum.

Uses continuum-relative (not broad-band) flux and Doppler-shifted empirically
observed HIRES templates. Not a general companion probability or contrast curve.
The SpecMatch-Emp 2016 library is from Yee et al. 2017 / zenodo.168084.
"""
import numpy as np, pandas as pd, h5py, json, time, sys
from scipy.ndimage import uniform_filter1d,gaussian_filter1d,maximum_filter1d
from scipy.interpolate import CubicSpline
from scipy.signal import correlate,correlation_lags
from hip_specmatch_data import H5,ST,OUTPUT
from hip_specvel import arrays, ESODIR, fits, metadata, inrange, LINES, ATM
from hip_blends import normflux
C=299792.458
VO=41.45
TEMP=np.array([3200,3600,4100,4800,5600])
WIDTH=np.array([170,150,180,210,220])
@np.errstate(invalid='ignore',divide='ignore')
def hp(f,k=51):
    use=np.isfinite(f)&(f>.0)&(f<2.5)
    m=gaussian_filter1d(np.where(use,f,0.),k,axis=-1,mode='nearest')
    w=gaussian_filter1d(use*1.,k,axis=-1,mode='nearest')
    select=(w>.8)&use&(m>.05)
    return np.where(select,w*f/m-1.,0.)
def master():
    out=ST/'coadd_wide.npz'
    if not out.is_file():
        w,f,e,step=arrays()
        with fits.open(next(ESODIR.glob('ESPRESSO_*s1d.fits'))) as a:
            wa=np.array(a[1].data[0]['WAVE_AIR'],dtype=float)
            assert np.array_equal(w,a[1].data[0]['WAVE'])
        q=(w>4900.)&(w<6500.)
        w=w[q];wa=wa[q]
        # Normalize the continuum separately in each exposure. Use time weights,
        # not inverse line fluxes, so a line of fixed depth remains unchanged.
        flux=[];err=[]
        for y,s in zip(f[:,q],e[:,q]):
            u,v=normflux(y,s,n=4001)
            flux.append(u);err.append(v)
        flux=np.array(flux);err=np.array(err)
        wt=1./np.median(err,axis=1)**2
        z=np.median(flux,axis=0)
        good=(abs(flux-z)/err<6.)&np.isfinite(err)
        b=wt[:,None]*good
        est=(b*flux).sum(0)/np.maximum(1.e-9,b.sum(0))
        bad=(good.sum(0)<23)|(np.median(abs(flux-est)/err,axis=0)>1.35)
        np.savez(out,w=w,wa=wa,f=est,bad=bad,step=step/1.e3)
    return np.load(out)
def catalog():
    with h5py.File(H5,'r') as a:
        z=pd.DataFrame(a['params'][:])
        for key in z.columns[z.dtypes=='object']:
            z[key]=z[key].map(lambda s:s.decode('utf8'))
        w=a['wav'][:]
    assert np.array_equal(z.index,z.lib_index)
    assert np.ptp(np.diff(np.log(w)))<1e-12
    return z,w,np.median(np.diff(np.log(w)))*C
def load_grid():
    with h5py.File(H5,'r',rdcc_nbytes=1<<25,rdcc_nslots=30011) as a:
        # The HDF5 file stores groups of ten wavelengths per chunk.
        ff=a['library_spectra'][:]
    ok=(ff[:,2]>.5)&np.isfinite(ff[:,0])&(ff[:,0]>0)&(ff[:,0]<1.4)&(ff[:,1]>0)&(ff[:,1]<.07)
    return hp(np.where(ok,ff[:,0],np.nan)),ok
def compare_grid():
    z,w,dv=catalog()
    g=master()
    k=np.argmin(((z.Teff-5613.)/100.)**2+((z.logg-4.4)/.1)**2+((z.feh+.15)/.1)**2)
    with h5py.File(H5,'r') as a:
        spec=a['library_spectra'][:]
    star=hp(spec[k,0])
    print(z.loc[k,['source_name','Teff','logg','feh','vsini']].to_dict())
    print('effective dv',dv,'unusable',g['bad'].mean(),'library mask',spec[:,2].mean(),'NaN',np.isnan(spec[:,0]).mean())
    out=[]
    for key in ['w','wa']:
        for vo in [0.,VO]:
            s=hp(1.+np.interp(w*np.exp(vo/C),g[key],gaussian_filter1d(g['f'],2./g['step'])))
            for j in range(5):
                q=slice(j*14000,(j+1)*14000)
                d=correlation_lags(len(s[q]),len(s[q]))*dv
                cc=correlate(s[q],star[q],method='fft')/np.linalg.norm(s[q])/np.linalg.norm(star[q])
                im=cc.argmax()
                # Estimate subpixel maximum, preserving the sign of the actual lag.
                a,b,c=cc[im-1:im+2]
                v=d[im]+.5*(a-c)/(a-2*b+c)*dv
                out.append(dict(column=key,v0=vo,segment=j,wave=np.mean(w[q]),r=b,dv=v))
    out=pd.DataFrame(out)
    out.to_csv(OUTPUT/'wavelength.csv',index=False)
    print(out.round(3).to_string(index=False))
if __name__=='__main__' and 'grid' in sys.argv:compare_grid()


def library_set():
    cat,w,dv=catalog()
    bright=(cat.logg>4.1)&(cat.snr>60.)&(cat.vsini.fillna(2.)<6.)
    score=((cat.Teff-5613.)/300.)**2+((cat.logg-4.4)/.35)**2+((cat.feh+.15)/.28)**2
    # Split host-like templates into excluded controls, nuisance model and
    # secondary search/injection templates with no shared library spectra.
    pool=cat[bright&(abs(cat.Teff-5613.)<465.)].index.to_numpy()
    pool=pool[np.argsort(score[pool])]
    sample=pool[:96]
    train=sample[0::2];valid=sample[1::2]
    reserved=np.r_[train,valid]
    used=np.zeros(len(cat),bool);used[reserved]=True
    templates=[];inj=[]
    for i,(temp,width) in enumerate(zip(TEMP,WIDTH)):
        avail=cat[bright&~used&(abs(cat.Teff-temp)<=width)].index.to_numpy()
        if len(avail)<6 and temp==5600:
            # The 5600 K secondary and host may share Teff. Reserve the least
            # similar G dwarfs for designing the secondary search.
            kk=np.r_[train[-6:],valid[-6:]]
            train=train[:-6];valid=valid[:-6]
            avail=np.r_[kk,avail]
        merit=((cat.Teff-temp)/width)**2+((cat.feh+.1)/.4)**2
        avail=avail[np.argsort(merit[avail])][:16]
        assert len(avail)>=5,(temp,avail)
        used[avail]=True
        templates.append(avail[::2]);inj.append(avail[1::2][:4])
    s=cat.copy()
    s['role']='';s['proxy']=np.nan
    s.loc[train,'role']='basis';s.loc[valid,'role']='check'
    for temp,ids,jj in zip(TEMP,templates,inj):
        s.loc[ids,'role']='search';s.loc[jj,'role']='inject'
        s.loc[np.r_[ids,jj],'proxy']=temp
    assert (s.role!='').sum()==len(train)+len(valid)+sum(map(len,templates+inj))
    s.to_csv(OUTPUT/'roles.csv',index=False)
    return cat,w,dv,train,valid,templates,inj
def align_master(g,w,sigma):
    # The ESO WAVE_AIR column and the unshifted HIRES library refer to air.
    w0=w*np.exp(VO/C)
    ym=np.interp(w0,g['wa'],gaussian_filter1d(g['f'],sigma/g['step']))
    ok=np.interp(w0,g['wa'],maximum_filter1d(g['bad'],size=15)*1.)==0.
    return hp(1.+ym),ok
def spectra_for_test(sigma=2.,keck=False):
    cat,w,dv,basis,valid,templates,inj=library_set()
    lib,ok=load_grid()
    ym,gm=align_master(master(),w,sigma)
    if keck:
        src=np.load(ST/('keck_'+str(keck)+'.npz'))
        ym=src['y'];gm=src['mask']
    smask=gm&~inrange(w,ATM+LINES)&(ok[basis,:].mean(0)>.87)
    smask&=(w>=5000.)&(w<=6390.)
    spectra=[];temp=[]
    for ids in templates:
        t=np.divide(np.sum(lib[ids],axis=0),np.maximum(ok[ids].sum(axis=0),1))
        t[ok[ids].sum(axis=0)<2]=0.
        temp.append(t)
    # Replace masked control pixels with the library mean, never zeroing a
    # deep absorption line on the sole basis of an anomalous control pixel.
    model=np.divide(np.sum(lib[basis],axis=0),np.maximum(ok[basis].sum(axis=0),1))
    def fill(ids):
        f=lib[ids]
        return np.where(ok[ids],f,model)
    train=fill(basis)
    spectra.append(ym)
    meta=[dict(tag='primary',idx=-1,name=('Keck'+str(keck) if keck else 'ESPRESSO'),v=0.,temp=5613,teff=5613)]
    for idx,arr in zip(valid,fill(valid)):
        meta.append(dict(tag='control',idx=int(idx),name=cat.source_name[idx],v=0.,temp=5613,teff=cat.Teff[idx]))
        spectra.append(arr)
    # Fixed fractions can be obtained exactly by linear combination of the
    # filtered spectra. Refit host shifts, line strengths and widths each time
    # via projection with a fixed nuisance subspace below.
    rng=np.random.default_rng(1203771)
    for t,ids in zip(TEMP,inj):
        for idx in ids:
            z=lib[idx]
            x=np.arange(len(z))
            for dv0 in np.r_[-1.,1.]:
                vels=np.r_[0.,6.,12.,rng.uniform([16.,31.,46.,66.,91.,118.],[30.,45.,65.,90.,117.,148.])]
                if dv0<0:vels=vels[1:]
                for v in vels*dv0:
                    m=np.interp(x-v/dv,x,z,left=0.,right=0.)
                    meta.append(dict(tag='injected',idx=int(idx),name=cat.source_name[idx],v=v,temp=t,teff=cat.Teff[idx]))
                    spectra.append(m)
    return w,dv,smask,train,np.array(temp),pd.DataFrame(meta),np.array(spectra)
def orth(x,m,npc=5):
    # Fit local velocity and profile broadening as linear nuisance terms.
    mu=x.mean(0)
    u=np.gradient(mu)
    z=np.linspace(-1.,1.,len(mu))
    base=np.array([np.ones_like(z),z,mu,u,np.gradient(u),mu*z,u*z])
    Q=np.linalg.qr(base[:,m].T,mode='reduced')[0]
    if npc==0:return Q
    tr=x[:,m]-(x[:,m]@Q)@Q.T
    vals,U=np.linalg.eigh(tr@tr.T)
    Xi=tr.T@U[:,-npc:]/np.sqrt(vals[-npc:])
    return np.column_stack((Q,Xi))
def statsrows(n,sc,active):
    # Scattering contributions between independent wavelength blocks.
    # These errors quantify consistency between chunks, not a hypothesis test.
    den=n[active].sum(0)
    num=sc[active].sum(0)
    beta=num/den
    score=sc[active]-n[active,None]*beta
    b=len(score)
    u=np.sqrt(b/(b-1)*np.sum(score*score,axis=0))/den
    return beta,u
def band_project(w,dv,smask,train,temp,meta,spectra,npc=5,step=1536,vmax=150):
    # Shifted empirical components, identical mask and projection in each fit.
    shifts=np.arange(-int(vmax/dv),int(vmax/dv)+1,dtype=int)
    offset=shifts*dv
    den=[];num=[];center=[];res=[]
    for a in range(180,len(w)-180,step):
        start=a;end=min(a+step,len(w)-180)
        ix=np.arange(start,end)
        ok=smask[ix]
        if ok.sum()<200:continue
        q=orth(train[:,ix],ok,npc)
        j=ix[ok]
        y=np.ascontiguousarray(spectra[:,j])
        y-= (y@q)@q.T
        res.append([w[j].mean(),len(j),np.std(y[0]),np.median(np.std(y[1:1+(meta.tag=='control').sum()],axis=1)) if (meta.tag=='control').any() else np.nan])
        # A single shift is shared between all chunks. No artificial resets
        # at a block boundary, and no cyclic wraparound.
        td=temp[:,j[None,:]-shifts[:,None]]
        a=np.ascontiguousarray(td.reshape(-1,len(j)))
        u=a@q
        den.append(np.sum(a*a,axis=1)-np.sum(u*u,axis=1))
        num.append(y@a.T);center.append(w[j].mean())
    return np.array(center),np.array(res),np.array(den),np.array(num),offset
def evaluate(key,meta,center,res,n,sc,offset):
    out=OUTPUT/key;out.mkdir(exist_ok=True)
    meta.to_csv(out/'spectra.csv',index=False)
    pd.DataFrame(res,columns=['wave','npix','rms','rms_control']).to_csv(out/'blocks.csv',index=False)
    ref=meta.tag!='injected';live=np.nonzero(~ref)[0]
    all_v=np.tile(offset,len(TEMP))
    all_t=np.repeat(TEMP,len(offset))
    use=abs(all_v)>=10.
    # Restrict to positive amplitude. Raw maximum of studentized score
    # over all templates. A separate check at 0 km/s is kept.
    def store(label,active):
        coeff,u=statsrows(n,sc[:,ref],active)
        score=coeff/u
        result=[]
        for j in range(len(coeff)):
            ind=np.nonzero(use)[0][score[j,use].argmax()]
            row=meta.iloc[j].to_dict()
            row.update(tmax=all_t[ind],vmax=all_v[ind],beta=coeff[j,ind],err=u[j,ind],z=score[j,ind],mx=coeff[j,use].max())
            result.append(row)
        z=pd.DataFrame(result)
        z.to_csv(out/(label+'_peaks.csv'),index=False)
        df=pd.DataFrame(dict(temp=all_t,v=all_v,beta=coeff[0],u=u[0],score=score[0],
            ctrl_med=np.median(coeff[1:],axis=0),ctrl_sd=np.std(coeff[1:],axis=0),ctrl_zmax=score[1:].max(0)))
        df.to_csv(out/(label+'_curve.csv'),index=False)
        print(key,label,'peak',z.iloc[0][['tmax','vmax','beta','err','z','mx']].values,
              'control exceed',(z.z.values[1:]>=z.z[0]).sum(),'/',len(z)-1,flush=True)
        if label=='full':
            np.savez_compressed(out/'controls.npz',data=coeff,sigma=u,v=all_v,t=all_t)
            print(df[df.v==0.].round(5).to_string(index=False),flush=True)
        return z
    ix=np.arange(len(center))
    peak=store('full',ix)
    store('blue',ix[center<=np.median(center)])
    store('red',ix[center>np.median(center)])
    store('even',ix[::2]);store('odd',ix[1::2])
    z0=peak.z.iloc[0]
    z95=np.percentile(peak.z[1:],95)
    thresh=max(z0,z95)
    res=[]
    for frac in [.005,.01,.02,.05]:
        for a in range(0,len(live),24):
            sel=live[a:a+24]
            x=(1.-frac)*sc[:,0:1]+frac*sc[:,sel]
            b,u=statsrows(n,x,ix)
            z=b/u
            for j,k in enumerate(sel):
                m=meta.iloc[k]
                i=np.argmin(abs(all_v-m.v)+1000*(all_t!=m.temp))
                assert abs(all_v[i]-m.v)<.52
                match=abs(all_v-m.v)<=3.
                im=np.nonzero(match)[0][z[j,match].argmax()]
                ib=np.nonzero(use)[0][z[j,use].argmax()]
                res.append(dict(f=frac,idx=m.idx,teff=m.teff,temp=m.temp,v=m.v,b=b[j,i],u=u[j,i],
                    z=z[j,i],base=sc[:,0,i].sum()/n[:,i].sum(),
                    bmatch=b[j,im],zmatch=z[j,im],vfit=all_v[ib],tfit=all_t[ib],zfit=z[j,ib],bfit=b[j,ib],
                    threshold=thresh,detected=bool(abs(all_v[ib]-m.v)<=3. and z[j,ib]>thresh)))
    tab=pd.DataFrame(res)
    tab.to_csv(out/'injections.csv',index=False)
    tab['response']=(tab.b-(1.-tab.f)*tab.base)/tab.f
    z=tab[abs(tab.v)>=10.].groupby(['f','temp']).agg(n=('idx','size'),recovered=('detected','sum'),resp=('response','median'),med=('b','median'),roz=('z','median'))
    z.to_csv(out/'sensitivity.csv')
    print(z.round(4).to_string(),flush=True)
def test(key,npc=5,sigma=2.,keck=False):
    t=time.monotonic()
    setup=spectra_for_test(sigma,keck)
    print(key,'mask',int(setup[2].sum()),'shapes',[v.shape for v in setup[3:]],round(time.monotonic()-t,1),flush=True)
    center,res,n,sc,offset=band_project(*setup,npc=npc)
    print('projected',len(center),'rms',np.median(res[:,2:],axis=0),round(time.monotonic()-t,1),flush=True)
    evaluate(key,setup[5],center,res,n,sc,offset)
    print(key,'finished s',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='grid':continue
        key,rank,s,kk=arg.split(':')
        test(key,int(rank),float(s),kk if kk!='E' else False)

