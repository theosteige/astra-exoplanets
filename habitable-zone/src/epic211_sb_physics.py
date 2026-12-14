"""Conditional Gaia astrometry and RVS checks for same-period EBs on the K2 target.

Uses no target Poisson prior and no new time series. Requires the local posteriors
from epic211_sb_sample.py. Each EPIC extraction is an alternative.
"""
import sys,time,hashlib,os
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import logsumexp
from astropy.time import Time
from numba import njit
TOP=Path(__file__).resolve().parents[1]
D=TOP/'reports/epic211904757/validation/alternating'
W=Path('external_pixels/211904757/eb_joint')
sys.path[:0]=[str(TOP/i)for i in ['twin211','astrom211']]
import kepler_rvs as kr
from run_exclusion import load_mamajek_mlr
from run_diagnostics import build_design_matrix
P=kr.P1_REF;T0=kr.T0_BJD_REF
PI=np.pi
def posterior():
    dfs=[]
    for group in ('main','pixels'):
        z=pd.concat([pd.read_csv(W/f'{group}_{j}.csv.gz')for j in range(5728,5736)],ignore_index=True)
        assert not z.duplicated(['seed','sample']).any()
        z=z.set_index(['seed','sample']).sort_index()
        z['group']=group
        z['period'],z['t0']=(26.67147589,2454833.+2308.5064651)if group=='main'else(P,T0)
        dfs.append(z.reset_index())
    df=pd.concat(dfs,ignore_index=True)
    # Shared Sobol coordinates, reduction-specific periods and phase origins.
    # Only the orbital velocity and separation terms depend on P.
    assert not df.duplicated(['group','seed','sample']).any()
    names=[c for c in df if c.startswith('lw_')]
    df[names]=df[names].fillna(-np.inf)
    return df
def state(t,e,w,period,t0):
    # Identify inferior conjunction in the same convention as PyTransit.
    f0=.5*PI-w
    E0=2*np.arctan2(np.sqrt(1-e)*np.sin(.5*f0),np.sqrt(1+e)*np.cos(.5*f0))
    M=np.remainder((t[None,:]-t0[:,None])*(2*PI/period[:,None])+(E0-e*np.sin(E0))[:,None]+PI,2*PI)-PI
    ee=e[:,None]
    E=M+.85*np.sign(M)*ee
    for i in range(12):
        delta=(E-ee*np.sin(E)-M)/(1-ee*np.cos(E))
        E-=delta
        if np.max(np.abs(delta))<1.e-11:break
    assert np.max(np.abs(E-ee*np.sin(E)-M))<1.e-9
    x=np.cos(E)-ee;y=np.sqrt(1-ee**2)*np.sin(E)
    c=np.cos(w)[:,None];s=np.sin(w)[:,None]
    return c*x-s*y,s*x+c*y,1-ee*np.cos(E)
def photometry(tab):
    q=tab.q.to_numpy()
    _,interp=load_mamajek_mlr(TOP/'astrom211/data/mamajek_mlr.txt')
    # Flux estimates for the photocenter. No static SED likelihood included.
    m=np.full_like(q,.323295)
    sed=pd.read_csv(TOP/'sed211/results/lr_vs_q.csv')
    ms=np.interp(q,sed.q,sed.post_M1_mean_conservative)
    def gamma(a):return 10**(-.4*(interp(np.log10(q*a))-interp(np.log10(a))))
    g=gamma(m);gb=gamma(ms)
    assert min(q*ms)>.075 and np.all((g>0)&(g<=1)) and np.all((gb>0)&(gb<=1))
    return m,ms,g,gb
def astrometric_inputs():
    d=pd.read_csv(TOP/'astrom211/results/target_transits.csv')
    t=Time(d.t_yr.to_numpy()+2017.5,format='jyear',scale='tcb').tdb.jd
    assert len(d)==47
    # Crosscheck 21 shared field transits, including the physical CCD lag.
    v=pd.read_csv(TOP/'rvs211/results/epoch_rvs_comparison.csv')
    cross=d.assign(bjd_al=t).merge(v[['transit_id','bjd_tdb']],on='transit_id')
    assert len(cross)==21 and ((cross.bjd_tdb-cross.bjd_al)*86400).between(45,65).all()
    designs={}
    for model in ('cal','p90'):
        std=d['err_'+model+'_mas'].to_numpy()
        mat=build_design_matrix(d,6)/std[:,None]
        Q=np.linalg.qr(mat)[0]
        y=d.w_al.to_numpy()/std
        r=y-Q@(Q.T@y)
        if model=='cal':assert abs(r@r-40.17)<.05
        designs[model]=(std,Q,r)
    return d.sin_psi.to_numpy(),d.cos_psi.to_numpy(),t,designs
def orbit_velocity(tab,t,m):
    q,e,w,ci=[tab[k].to_numpy()for k in ('q','e','w','ci')]
    x,_,r=state(t,e,w,tab.period.to_numpy(),tab.t0.to_numpy())
    amp=(2*PI*kr.G_SI*kr.MSUN_KG*m*(1.+q)/(86400*tab.period.to_numpy()))**(1/3)*np.sqrt((1.-ci**2)/(1-e**2))/1000
    v=amp[:,None]*(x/r+(e*np.cos(w))[:,None])/(1+q[:,None])
    return np.ascontiguousarray(q[:,None]*v),np.ascontiguousarray(-v)
def astro_grid(tab,count=96):
    sp,cp,t,designs=astrometric_inputs()
    angle=2*PI*np.arange(count)/count
    cs=np.cos(angle)[None,:];sn=np.sin(angle)[None,:]
    out=[]
    for i in range(0,len(tab),2048):
        a=tab.iloc[i:i+2048]
        q,e,w,ci,m,ms,g,gb,f=[a[k].to_numpy()for k in ('q','e','w','ci','mass','split','g','gb','f')]
        x,y,r=state(t,e,w,a.period.to_numpy(),a.t0.to_numpy())
        # Integrate unknown node and both senses of inclination. At node
        # zero the ascending axis points north, rotating through east.
        arr={}
        for model,m1,light,noise in [('base',m,g/(1+g),'cal'),('blend',ms,gb/(1+gb),'cal'),
                ('weak',ms,gb/(1+gb),'p90'),('band',ms,f,'p90')]:
            std,Q,rw=designs[noise]
            alpha=((a.period.to_numpy()/365.256)**2*m1*(1+q))**(1/3)*12.59034067*(q/(1+q)-light)
            marg=[];prof=[]
            for sense in (1,-1):
                dy=sense*ci[:,None]*y
                s=(x*cp+dy*sp)*alpha[:,None]/std
                c=(x*sp-dy*cp)*alpha[:,None]/std
                s-=(s@Q)@Q.T;c-=(c@Q)@Q.T
                xx=np.sum(s*s,axis=1)[:,None];yy=np.sum(c*c,axis=1)[:,None];xy=np.sum(s*c,axis=1)[:,None]
                t1=(s@rw)[:,None];t2=(c@rw)[:,None]
                lr=t1*cs+t2*sn-.5*(xx*cs**2+2*xy*cs*sn+yy*sn**2)
                marg.append(logsumexp(lr,axis=1)-np.log(count));prof.append(lr.max(1))
            arr['al_'+model]=np.logaddexp(*marg)-np.log(2)
            arr['almax_'+model]=np.maximum(*prof)
            arr['alpha_'+model]=alpha
        out.append(pd.DataFrame(arr))
    return pd.concat(out,ignore_index=True)
@njit(cache=False)
def fast_profiles(v1,v2,ratio,grid,corr,diag,gram,vmin,dv):
    # Same Gram-matrix GLS expressions as twin211. Different flux ratio
    # for every orbit, with global line contrast profiled on [0.65,1.35].
    out=np.empty((len(v1),len(grid)))
    for i in range(len(v1)):
        primary=1./(1.+ratio[i]);secondary=1-primary
        for j in range(len(grid)):
            b=0.;norm=0.;gamma=grid[j]
            for k in range(v1.shape[1]):
                x=(v1[i,k]+gamma-vmin)/dv;y=(v2[i,k]+gamma-vmin)/dv
                ix=int(x);iy=int(y);fx=x-ix;fy=y-iy
                u=1.-fx;v=1.-fy
                a1=corr[k,ix]*u+corr[k,ix+1]*fx
                a2=corr[k,iy]*v+corr[k,iy+1]*fy
                g1=diag[k,ix]*u+diag[k,ix+1]*fx
                g2=diag[k,iy]*v+diag[k,iy+1]*fy
                cross=u*(gram[k,ix,iy]*v+gram[k,ix,iy+1]*fy)+fx*(gram[k,ix+1,iy]*v+gram[k,ix+1,iy+1]*fy)
                b+=a1*primary+a2*secondary
                norm+=primary*primary*g1+secondary*secondary*g2+2*primary*secondary*cross
            depth=min(1.35,max(.65,b/max(1.e-12,norm)))
            out[i,j]=depth*b-.5*depth*depth*norm
    return out
def spectral(tab,style='base',pilot=False):
    data=kr.load_rvs_dataset(TOP)
    wh=kr.build_epoch_whitening(data['wl'],data['F'],data['masks'],data['sig_emp'],cov_mode='nom',poly_deg=1)
    dv=1.
    g_grid=np.arange(-92.,-28.01,.99)
    v1=[];v2=[]
    for i in range(0,len(tab),4096):
        a=tab.iloc[i:i+4096]
        m=a.mass.to_numpy()if style=='base'else a.split.to_numpy()
        va,vb=orbit_velocity(a,data['t_bjd'],m)
        v1.append(va);v2.append(vb)
    v1=np.vstack(v1);v2=np.vstack(v2)
    # Choose grid boundaries so even the fastest near-periastron draws cannot
    # be spuriously clipped. Use the same grid for the null and double model.
    lo=np.floor(min(v1.min(),v2.min())+g_grid.min())-2.
    hi=np.ceil(max(v1.max(),v2.max())+g_grid.max())+2.
    assert hi-lo<1140
    print('spectra',style,'support',len(tab),'velocities',lo,hi,flush=True)
    f=tab.f.to_numpy();ratio=f/(1-f)
    if style=='band':ratio=np.sqrt(ratio*tab.gb.to_numpy())
    if style=='dark':ratio=ratio*0.
    nuisance=[(11500.,0.),(10000.,10.)]if pilot else [(R,v)for R in [8500.,10000.,11500.,12500.]for v in [0.,10.,25.]]
    profile=[];marg=[];nul=[];wide=[];at_edge=[]
    for R,vs in nuisance:
        t0=time.monotonic()
        tw,tf=kr.build_rvs_template(data['wl_hi'],data['fl_3500_m05'],data['fl_3500_m00'],
          feh=-.21 if style=='base'else -.41,R_eff=R,vsini_kms=vs)
        eng=kr.GramGLSEngine(wh,tw,tf,v_min=lo,v_max=hi,dv=dv)
        raw=fast_profiles(v1,v2,ratio,g_grid,eng.b1,eng.g11_diag,eng.G11,lo,dv)
        ref=np.repeat(g_grid[:,None],24,axis=1)
        single=-.5*(eng.eval_batch(ref,ref,qL=0.)[0]-sum(eng.yy))
        for j in [0,len(tab)//3,len(tab)-1]:
            direct=-.5*(eng.eval_batch(v1[j]+ref,v2[j]+ref,qL=ratio[j])[0]-sum(eng.yy))
            assert abs(raw[j]-direct).max()<2.e-8
        assert abs(single.max()-max(single[1:-1]))<1.e-8
        edge=(np.argmax(raw,axis=1)==0)|(np.argmax(raw,axis=1)==len(g_grid)-1)
        at_edge.append(edge)
        profile.append(raw.max(1));marg.append(logsumexp(raw,axis=1)-np.log(len(g_grid)))
        nul.append([single.max(),logsumexp(single)-np.log(len(g_grid))])
        wide.append(vs>10.)
        del eng,raw
        print(R,vs,round(time.monotonic()-t0,2),round(edge.mean(),7),flush=True)
    nul=np.array(nul);profile=np.stack(profile);marg=np.stack(marg);wide=np.array(wide)
    r={}
    for k,select in [('nom',~wide),('rot',np.ones(len(wide),bool))]:
        r['spec_'+style+'_'+k]=logsumexp(marg[select],axis=0)-logsumexp(nul[select,1])
        r['specmax_'+style+'_'+k]=profile[select].max(0)-nul[select,0].max()
    r['edge_'+style]=np.any(at_edge,axis=0)
    return pd.DataFrame(r)
def main(mode,limit=0):
    z=posterior()
    if limit:z=z.iloc[::max(1,len(z)//limit)].reset_index(drop=True)
    z['mass'],z['split'],z['g'],z['gb']=photometry(z)
    print('support',z.shape,flush=True)
    if mode=='al':v=astro_grid(z)
    else:v=spectral(z,mode,pilot=bool(limit))
    tab=pd.concat([z[['group','seed','sample']],v],axis=1)
    if limit:print(v.describe().T.round(4).to_string());return
    tab.to_parquet(W/f'values_{mode}.parquet',index=False,compression='zstd')
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 0)
