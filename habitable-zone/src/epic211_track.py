"""Conditional companion tracks in Gaia, WFCAM and the three K2 campaigns.

Use the observed offsets only once per instrument. The same Keplerian
orbit and luminosity law must fit all the archived observations.
This is a retrospective sensitivity calculation for secondary hosts.
"""
from functools import lru_cache
from pathlib import Path
import argparse, hashlib, json, gzip
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric_posvel
from scipy.interpolate import RegularGridInterpolator
import epic211_focal as fl
import epic211_track_bank as bank

D=bank.D
IR=fl.ROOT/'irpos211/results'
AST=fl.ROOT/'astrom211/results/target_transits.csv'
EPOCH=2017.5
IMASS=fl.M
AF=fl.late
def put(p,b):
    if p.exists():
        assert p.read_bytes()==b,p
    else:
        with p.open('xb')as f:f.write(b)
def table(name,df):
    data=df.to_csv(index=False,float_format='%.13g').encode()
    p=D/name
    put(p,gzip.compress(data,mtime=0) if p.suffix=='.gz' else data)
    print(name,len(df),fl.sha(p),flush=True)

@lru_cache(None)
def centroid():
    t=pd.read_csv(IR/'ukirt_k_centroid_response_grid.csv')
    keys=['sep_as','pa_deg','dK_mag']
    t=t.sort_values(keys)
    assert not t.duplicated(keys).any()
    axes=[np.unique(t[k]) for k in keys]
    x=t[['mu_K_xi_plus_mas','mu_K_eta_plus_mas']].to_numpy().reshape(12,12,8,2)
    assert np.array_equal(axes[1],np.arange(0,360,30))
    a=np.r_[axes[1],360.]
    grid=RegularGridInterpolator((axes[0],a,axes[2]),np.concatenate([x,x[:,:1]],axis=1))
    np.testing.assert_allclose(grid(t[keys].to_numpy()),x.reshape(-1,2),atol=1.e-10)
    np.testing.assert_allclose(grid([[.25,0.,4.]]),grid([[.25,360.,4.]]))
    d=json.loads((IR/'target_irpos_summary.json').read_bytes())
    h=fl.sha(fl.ROOT/'irpos211/PROTOCOL.md')
    assert h==d['protocol_sha256']
    return d,grid

@lru_cache(None)
def astrometry():
    # Match the AL fit sign convention. Reversing the pseudocolour column
    # changes neither the fitted subspace nor an ICRS position prediction.
    d,_=centroid()
    epoch=d['epoch_jyr_tcb']
    assert abs(epoch-fl.KDATE)<1.e-6 and fl.TREF==EPOCH
    stars=pd.read_parquet(fl.ROOT/'long211/data/gaia_dr4_field_30arcmin.parquet',
                          columns=['source_id','ra','dec'])
    star=stars[stars.source_id==660995883467817472]
    assert len(star)==1
    ra,de=np.radians(star.iloc[0][['ra','dec']].to_numpy(dtype=float))
    re=get_body_barycentric_posvel('earth',Time(epoch,format='jyear',scale='tcb'))[0].xyz.to_value('au')
    pf=-re@np.array([[-np.sin(ra),np.cos(ra),0.],
                    [-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)]]).T
    G=pd.read_csv(AST)
    tm=G.t_yr.to_numpy()
    sin=G.sin_psi.to_numpy()
    cos=G.cos_psi.to_numpy()
    X=np.column_stack([sin,cos,G.pf_al,tm*sin,tm*cos,-G.cf_al])
    Xk=np.array([[1.,0.,pf[0],epoch-EPOCH,0.,0.],[0.,1.,pf[1],0.,epoch-EPOCH,0.]])
    _,ss,cc,models=fl.designs()
    np.testing.assert_allclose(ss,sin)
    np.testing.assert_allclose(cc,cos)
    proj={}
    for name,(sig,Q,r) in models.items():
        # Conditional prediction that already marginalizes linear nuisance
        # parameters. A true linear motion must cancel for every sky angle.
        fit=np.linalg.pinv(X/sig[:,None])/sig
        op=Xk@fit
        np.testing.assert_allclose(op@X,Xk,atol=1.e-12)
        np.testing.assert_allclose((X/sig[:,None])@np.linalg.pinv(X/sig[:,None]),Q@Q.T,atol=1.e-10)
        assert np.max(np.abs(op@(sig*r)))<1.e-9
        cov=(op*sig)@(op*sig).T
        assert np.sqrt(np.diag(cov)).max()<.2
        proj[name]=(sig,Q,r,op)
    return np.r_[tm,epoch-EPOCH],sin,cos,proj

def position_lr(bias,mode,extra=1.):
    # Unknown 2D covariance. With d degrees of freedom the reference
    # sample-covariance predictive kernel is (1 + T²/d)^(-(d+1)/2).
    r=centroid()[0][mode]
    obs=np.array([r['d_xi_mas'],r['d_eta_mas']])
    W=np.linalg.inv(np.array(r['cov_tot_mas2']))
    df=r['dof']
    assert df>2
    u=obs@W@obs
    np.testing.assert_allclose(u,r['d2'],rtol=1.e-8)
    res=obs-bias
    v=np.einsum('ij,ij->i',res,res@W)
    return np.exp(.5*(df+1.)*(np.log1p(u/df/extra**2)-np.log1p(v/df/extra**2)))

def geometry(t):
    # K2 stamps are referenced to the light centroid. Allow the missing
    # light from B to be shifted toward A by the fractional Kp contribution
    # of B. Also retain a fixed-primary alternative.
    years,_,peak,base=bank.kernels()
    x,y=AF.mo.xy(t,years-EPOCH)
    rk=np.hypot(x,y)
    h=1./(1.+10**(-.4*t.kp.to_numpy()))[:,None]
    inside=(np.max(np.maximum(abs(x),abs(y)),axis=1)<=3000.)
    a=np.ones((4,len(t)))
    box=x[inside]/1000.,y[inside]/1000.
    u=bank.measure(box[0]*h[inside],box[1]*h[inside])
    f=bank.loglr(u,peak,base)
    a[:2,inside]=np.exp(f)
    a[2,inside]=np.exp(bank.loglr(u,peak,base,width=1.5)[0])
    a[3,inside]=np.exp(bank.loglr(bank.measure(*box),peak,base)[0])
    assert np.isfinite(a).all() and np.all(a>0.)
    # Outside the tested grid, decline spatial credit on this trial.
    travel=np.max(np.hypot(x-x[:,0,None],y-y[:,0,None]),axis=1)
    return a,inside,rk.mean(axis=1),travel

def joint(t,masks):
    years,s,c,ops=astrometry()
    x,y=AF.mo.xy(t,years)
    dx,dy=x[:,-1],y[:,-1]
    rho=np.hypot(dx,dy)/1000.
    pa=np.degrees(np.arctan2(dx,dy))%360.
    dk=t.dk.to_numpy()
    gflux=10.**(-.4*t.dg.to_numpy())[:,None]
    mu=(t.q.to_numpy()/(1+t.q.to_numpy()))[:,None]
    af,sm,cf,old,far,ast=masks
    visible=~(af|sm|cf|far)
    sky=~(cf|far)
    comp,all8,forced,weak=fl.k_response(rho,pa,dk,old)
    # Use one UKIRT observable per separation. Beyond .70 arcsec leave a
    # gap to .75 in the conservative substitution. No unmeasured contrast
    # assigned to the centroid grid.
    near=(rho>=.15)&(rho<=.70)&(dk>=2.)&(dk<=5.5)
    img=rho>=.75
    kpull=np.zeros((len(t),2))
    kpull[near]=centroid()[1](np.column_stack([rho[near],pa[near],dk[near]]))
    ir_motion=-mu*np.column_stack([dx,dy])+kpull
    pr=x[:,:-1]*s+y[:,:-1]*c
    ac=x[:,:-1]*c-y[:,:-1]*s
    # Static limit used in the irpos study, now along each trajectory.
    win=np.exp(-.5*((pr/140.)**2+(ac/350.)**2))
    def motion(mode,weight,err='p90'):
        sig,Q,r,A=ops[err]
        z=(weight/(1.+weight)-mu)*pr
        d=ir_motion-z@A.T
        w=z/sig
        w-=(w@Q)@Q.T
        power=np.einsum('ij,ij->i',w,w)
        cross=2.*(w@r)
        dev=power-cross
        if mode=='light' and ast is not None:
            # Previous signed and best-node projection use these values.
            assert np.array_equal(power-np.abs(cross)>=36.,ast)
        ll=np.exp(-.5*dev)
        loose=np.exp(-.5*(power-np.abs(cross))/1.5**2)
        assert np.isfinite(ll).all()
        def k(label,image,scale=1.):
            kr=np.where(img,image,1.)
            kr[near]=position_lr(d[near],label,scale)
            return kr
        g=k('primary_all22_q2',forced)
        conservative=k('primary_all22_q2_cons_boot84',weak,1.5)
        cc=k('cubic_all22_c3',forced)
        chance=k('primary_all22_q2_cons_boot84',comp)
        return ll,loose,g,conservative,cc,chance,power,np.hypot(d[:,0],d[:,1])
    l0,h0,k0,w0,_,_,_,_=motion('light',gflux)
    lp,hp,kp,wp,_,_,_,_=motion('primary',0.)
    a,aw,k,kw,kc,ks,power,bias=motion('window',win*gflux)
    m,inside,km,travel=geometry(t)
    mix=np.maximum.reduce([l0*k0,lp*kp,a*k])
    loose=np.maximum.reduce([h0*w0,hp*wp,aw*kw])
    k2wide=np.maximum.reduce([m[1],m[2],m[3]])
    # These are alternatives. The weak cases use a supremum over choices,
    # not extra draws of the same data. The 10% floor is a sensitivity
    # parameter only. AF and astrometry share visits.
    base=visible*a*k
    cases=dict(
       earlier_coupled=visible*l0*forced,
       earlier_weak=visible*h0*weak,
       old_plus_k2=visible*l0*forced*m[0],
       per_epoch=base*m[0],
       no_k2=base,
       no_ir=visible*a*m[0],
       no_al=visible*k*m[0],
       no_images=(~far)*a*k*m[0],
       no_gaia_images=sky*a*k*m[0],
       no_astro_images=sky*k*m[0],
       phot_center=visible*l0*k0*m[0],
       primary_center=visible*lp*kp*m[0],
       cubic=visible*a*kc*m[0],
       completeness=visible*a*ks*m[0],
       loose_k2=base*k2wide,
       free_flux=base*m[1],
       no_k2_pull=base*m[3],
       max_response=visible*mix*k2wide,
       relaxed=visible*loose*k2wide,
       relaxed_no_k2=visible*loose,
       relaxed_no_ir=visible*np.maximum.reduce([aw,h0,hp])*k2wide,
       relaxed_no_images=(~far)*loose*k2wide,
       ir_floor=(~far)*np.minimum(np.where(af|sm|cf,.1021,1.),np.maximum.reduce([aw,h0,hp]))*np.maximum(.10,kw)*k2wide,
       al_gap=visible*np.where((rho>.04)&(rho<1.),1.,a)*k*m[0],
       al_gap_loose=visible*np.where((rho>.04)&(rho<1.),kw,loose)*k2wide,
       k2_only=(~far)*m[0],
       ir_only=(~far)*k,
       orbit_only=(~far).astype(float))
    assert np.isfinite(np.stack(list(cases.values()))).all()
    return cases,dict(uk_rho=rho,uk_bias=bias,uk_use=near,k2_mean_mas=km,
        k2_in=inside,k2_travel=travel,k2_weight=m[0],al_power=power)

def weighted(key,packed,source):
    law,n,seed=key.split('_')
    pop=AF.newpop(int(n),int(seed),law)
    assert source['mask']==hashlib.sha256(packed.tobytes()).hexdigest()
    masks=np.unpackbits(packed,axis=1).astype(bool)
    assert masks.shape==(6,len(pop))
    l,info=joint(pop,masks)
    lr=pd.read_csv(AF.colors.LR)
    spec=np.where(pop.q<=.23,1.,np.interp(pop.q,lr.q,lr.lr_weakest_supportable))
    weight=AF.joint.prior(pop)*spec
    group=np.searchsorted(IMASS,pop.m2.to_numpy(),side='right')-1
    counts=np.bincount(group,minlength=len(IMASS)-1)
    assert counts.min()>400
    def average(x):
        return np.bincount(group,weights=weight*x,minlength=len(IMASS)-1)/counts
    rates={k:average(x) for k,x in l.items()}
    old=fl.odds.D/('orbit_'+key+'.csv')
    assert fl.sha(old)==source['old_summary']
    af,sm,cf,oldk,far,ast=masks
    ok=~(af|sm|cf|far|ast)
    np.testing.assert_allclose(average(ok),pd.read_csv(old).noK,rtol=1.e-9,atol=1.e-14)
    np.testing.assert_allclose(average(ok*np.where(oldk,.1,1.)),pd.read_csv(old).strict,rtol=1.e-9,atol=1.e-14)
    h=dict(law=law,seed=int(seed))
    obs=[]
    for sch in ['earlier_coupled','per_epoch','relaxed','al_gap','no_k2','no_images']:
        for label in ['radius_base','flat_base']:
            dim=fl.odds.spectra(law,'primary_'+label)[0].mean(axis=0)
            tr=weight*l[sch]*dim.sum(axis=1)[group]/counts[group]
            z=tr.sum()
            assert z>=0.
            if not z:continue
            def mean(y):return (tr*y).sum()/z
            np.testing.assert_allclose(z,dim.sum(axis=1)@rates[sch],rtol=1.e-10)
            obs.append(dict(**h,model=sch,shape=label,total=z,
                sub_080=mean(pop.m2<.08),inside_K2=mean(info['k2_in']),
                ir_centroid=mean(info['uk_use']),move_15=mean(info['k2_travel']>15.),
                under_40mas=mean(info['k2_mean_mas']<40.),over_600mas=mean(info['k2_mean_mas']>600.),
                common_k2=mean(info['k2_weight']),al_below9=mean(info['al_power']<9.),
                ess=z*z/(tr@tr)))
    return pd.DataFrame([{**h,'mode':k,'index':i,'mlo':IMASS[i],'mhi':IMASS[i+1],
             'n':counts[i],'rate':v} for k,y in l.items()for i,v in enumerate(rates[k])]),obs

def run():
    assert fl.sha(bank.P)=='84bd02b378e3fa90bdcfe5535eb966630d380782c3e4da1e16e30b81a32573c3'
    bank.check()
    hashes=json.loads((fl.D/'source_hashes.json').read_bytes())
    z0=[];detail=[]
    with np.load(fl.D/'mask.npz')as f:
        assert set(f.files)==set(hashes)
        for name in sorted(f.files):
            a,b=weighted(name,f[name],hashes[name])
            z0.append(a);detail.extend(b)
            print(name,len(a),flush=True)
    rates=pd.concat(z0,ignore_index=True)
    assert (rates.rate>=0.).all()
    table('track_weights.csv.gz',rates)
    table('leverage.csv',pd.DataFrame(detail))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use Python without -O')
    run()

