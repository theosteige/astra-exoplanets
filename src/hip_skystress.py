"""Assess telluric and sky confounding of the tentative 2P moving spectrum.
Spectral projections remove host nuisance, time modes, and sky lines with an
arbitrary amplitude per epoch. Cross-terms and the resulting attenuation
of the science template are included. No multiplication into a transit FPP.
"""
from hip_blend_checks import *
from astropy import units as un
from astropy.coordinates import EarthLocation, get_body_barycentric_posvel
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
from scipy.linalg import orth,pinvh
def geom():
    m=metadata().copy()
    hh=[fits.getheader(ESODIR/f'ESPRESSO_{i:02d}_s1d.fits') for i in m.idx]
    t=Time([h['MJD-OBS']+h['EXPTIME']/172800. for h in hh],format='mjd',scale='utc')
    def val(k):return np.array([h['ESO TEL'+c[-1]+' '+k] for h,c in zip(hh,m.unit)])
    site=EarthLocation.from_geodetic(val('GEOLON')*un.deg,val('GEOLAT')*un.deg,val('GEOELEV')*un.m)
    def body(name):
        a,b=get_body_barycentric_posvel(name,t)
        return a.xyz.to_value(un.km),b.xyz.to_value(un.km/un.s)
    earth,ve=body('earth');moon,vm=body('moon');sun,vs=body('sun')
    offset,dv=site.get_gcrs_posvel(t)
    obs,vo=earth+offset.xyz.to_value(un.km),ve+dv.xyz.to_value(un.km/un.s)
    def unit(u):return u/np.linalg.norm(u,axis=0)
    def dot(a,b):return (a*b).sum(0)
    # Leading-order Doppler shift for sunlight reflected from the Moon and
    # scattered near the telescope. Neglect light time, phase and disk details.
    z=dot(vm-vs,unit(moon-sun))+dot(vo-vm,unit(obs-moon))
    r=np.deg2rad(hh[0]['RA']);d=np.deg2rad(hh[0]['DEC'])
    n=np.array([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)])[:,None]
    m['lrv']=z
    m['moon_alt']=np.rad2deg(np.arcsin(dot(unit(moon-obs),unit(obs-earth))))
    m['sun_alt']=np.rad2deg(np.arcsin(dot(unit(sun-obs),unit(obs-earth))))
    m['moon_bright']=.5*(1.+dot(unit(sun-moon),unit(obs-moon)))
    m['moon_dist']=np.rad2deg(np.arccos(dot(unit(moon-obs),n)))
    m['air']=val('AIRM START')
    m['seeing']=val('AMBI FWHM START')
    m['bc_calc']=dot(vo,n)
    assert abs(m.berv-m.bc_calc).max()<.020
    m.to_csv(DV/'sky_meta.csv',index=False)
    return m
def images(obj,label,v):
    full,star,info=reference(label,obj.wave)
    x=np.arange(len(star),dtype=float)
    T=np.zeros_like(obj.residual)
    for sel,X in obj.parts:
        shift=x[sel][None,:]-v[:,None]/VPIX
        r=np.floor(shift).astype(int);p=shift-r
        g=((1.-p)*star[r]+p*star[r+1])*np.sqrt(obj.pixweight[sel])
        T[:,sel]=blockproj(g,X)
    return T
def time_modes(obj,geom):
    b=geom.berv.values/24.
    cols=np.column_stack([b,b*b,b*b*b])
    unit=pd.get_dummies(geom.unit,dtype=float).values
    w=obj.timeweight;s=np.sqrt(w)
    mat=obj.residual*s[:,None]
    vec=np.linalg.eigh(mat@mat.T)[1][:,::-1]/s[:,None]
    ones=np.ones((len(w),1))
    return dict(base=ones,night=unit,season=np.column_stack([ones,b]),bary3=np.column_stack([ones,cols]),
        telescope=np.column_stack([unit,geom.air,geom.seeing,b,b*b,geom.t<2700]),eig1=np.column_stack([ones,vec[:,:1]]),
        eig3=np.column_stack([ones,vec[:,:3]]),eig6=np.column_stack([ones,vec[:,:6]]))
def temporal(w,M):
    z=np.sqrt(w)
    Q=orth(z[:,None]*M)
    return z[:,None]*(np.eye(len(w))-Q@Q.T)*z[None,:]
def nuisance(R,S):
    # Concatenated vectors of the time-shifted solar spectrum and variants.
    # Each receives an independent fitted amplitude every epoch.
    T=np.vstack(S)
    rs=R.shape[0];k=len(S)
    W=np.tile(R,(k,k))*(T@T.T)
    Winv=pinvh(W,rtol=1.e-9)
    def proj(A):
        return np.einsum('ij,ij->i',np.tile(R@A,(k,1)),T)
    return Winv,proj
def run(band,labels):
    m=geom()
    obj=preproc(**BANDS[band]);w=obj.timeweight
    sky=probes()['earth'];moon=sky+m.lrv.values
    S=images(obj,'HD20794',sky)
    L=images(obj,'HD20794',moon)
    dS=images(obj,'HD20794',sky+1.7)-images(obj,'HD20794',sky-1.7)
    modes=time_modes(obj,m)
    Y=obj.residual
    nuisance_set={}
    for name,M in modes.items():
        R=temporal(w,M)
        for this,B in [('none',[]),('sky',[S]),('moon',[L]),('drift',[S,dS])]:
            if name!='base' and this not in ('none','drift'):continue
            if B:
                cov,proj=nuisance(R,B)
                ys=proj(Y)
                if name=='base' and this in ('sky','moon'):
                    m[this+'_amp']=(cov@ys)*1e6
                    m[this+'_z']=m[this+'_amp']*1.e-6/np.sqrt(np.diag(cov))
                # Save reduced sufficient statistics. Recomputing dense pixel
                # products for every nuisance case is unnecessary.
                nuisance_set[(name,this)]=(R,cov,ys,[b for b in B])
            else:nuisance_set[(name,this)]=(R,None,None,[])
    m.to_csv(BD/('sky_'+band+'.csv'),index=False)
    rows=[]
    for label in labels:
        for tag,g,k,f in [('two',-40.,26.,2.),('alt',-39.,24.,2.),('one',24.,-84.,1.)]:
            A=images(obj,label,track(g,k,f));B=images(obj,label,track(g,-k,f))
            R=temporal(w,modes['base'])
            X=[Y,A,B,S,dS,L]
            # Precompute all pairwise spectral Gram matrices for the same trial.
            tot=np.vstack(X)
            G=(tot@tot.T).reshape(len(X),len(w),len(X),len(w)).transpose(0,2,1,3)
            K0=(G[1,1]*R).sum()
            for (method,skyname),(R,cov,ys,T) in nuisance_set.items():
                cross=(G[:3,:3]*R[None,None]).sum((2,3))
                if T:
                    matches=dict(drift=[3,4],moon=[5],sky=[3])[skyname]
                    B0=np.hstack([(G[:3,i]*R).sum(axis=1) for i in matches])
                    assert np.allclose(B0[0],ys,atol=.0001,rtol=1.e-6)
                    cross-=B0@cov@B0.T
                u=cross[1:,0];H=cross[1:,1:]
                coef=np.linalg.solve(H,u)*1e6
                sig=np.sqrt(np.diag(np.linalg.inv(H)))*1e6
                rows.append(dict(band=band,label=label,tag=tag,mode=method,sky=skyname,
                     power=H[0,0]/K0,single_amp=u[0]/H[0,0]*1e6,single_z=u[0]/np.sqrt(H[0,0]),
                     opposite_z=u[1]/np.sqrt(H[1,1]),corr=H[1,0]/np.sqrt(H[0,0]*H[1,1]),
                     d_amp=coef[0],d_sig=sig[0],b_amp=coef[1],b_sig=sig[1],
                     equal_amp=u.sum()/H.sum()*1e6,equal_sig=1.e6/np.sqrt(H.sum()),equal_z=u.sum()/np.sqrt(H.sum())))
            del A,B,tot,X
    t=pd.DataFrame(rows)
    t.to_csv(BD/('sky_nuisance_'+band+'.csv'),index=False)
    v=t.query('label=="GJ887" & tag=="two" & (mode=="base" | sky=="drift")')
    print(band, v[['mode','sky','power','single_amp','single_z','d_amp','d_sig','b_amp','b_sig','equal_z']].round(3).to_string(index=False),flush=True)
def summary():
    d=pd.concat([pd.read_csv(f) for f in sorted(BD.glob('sky_nuisance_*.csv'))],ignore_index=True)
    d.to_csv(DV/'sky_stress.csv',index=False)
if __name__=='__main__':
    for band in sys.argv[1:]:
        if band=='geom':
            x=geom()
            print(x[['t','berv','lrv','moon_alt','moon_bright','moon_dist','sun_alt']].round(1).to_string(index=False))
            continue
        run(band,['GJ887','HD20794','GJ699','HD22496'])
    if any(BD.glob('sky_nuisance_*.csv')):summary()

