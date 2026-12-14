"""Reconstruct the published-in-workspace WISE plate, then fit bound trajectories.

Each L1b row contributes only to a balanced two-coordinate mean. The
coadds, unTimely bands, CatWISE catalogs, and astrometric time derivatives
supply no additional likelihood factors. No time-domain photometry is used.
"""
import json,sys,hashlib
from pathlib import Path
from functools import lru_cache
from unittest.mock import patch
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.interpolate import RegularGridInterpolator
import epic211_bound_colour as bc
import epic211_track_ensemble as eg
from epic211_track_ensemble import t,ts,af,fl
ROOT=fl.ROOT
W=ROOT/'wise211'
D=t.D.parent/'neowise'
sys.path.insert(0,str(W/'scripts'))
import wise_astrom_core as wc
P=W/'results'
TARGET=660995883467817472

@lru_cache(None)
def calibration():
    details=json.loads((P/'target_wise_unblinded_summary.json').read_bytes())
    result=json.loads((P/'wise_orbital_modeling_bundle.json').read_bytes())['recommended_primary_L1b']
    assert details['target_source_id']==TARGET
    tg=details['target_gaia_dr4']
    tt=details['primary_V0_L1b']
    l=pd.read_parquet(W/'data/target_l1b_all_epochs.parquet')
    l=l[l.l1b_catalog=='neowiser_p1bs_psd'].copy()
    l=l[(l.qual_frame>0)&(l.qi_fact>=.9)&(l.saa_sep>=5.)&
       (l.moon_masked.astype(str).str[:2]=='00')&(l.cc_flags.astype(str).str[:2]=='00')&
       (l.nb==1)&(l.w1sat.fillna(0)==0)&(l.w2sat.fillna(0)==0)].copy()
    pm=np.array([tg['pmra'],tg['pmdec']])
    ra,dec,pa,pd0=wc.propagate_gaia_to_mjd(tg['ra'],tg['dec'],*pm,tg['parallax'],l.mjd.to_numpy())
    x,y=wc.tangent_offset_mas(l.ra.values,l.dec.values,ra,dec)
    def use(v):return abs(v-np.median(v))<3.5*max(20.,wc.robust_sigma(v))
    sel=(np.hypot(x,y)<2000.) & use(x)&use(y)
    assert sel.sum()==tt['n_exp_clean']==233
    m=l.mjd.values[sel]
    pf=np.column_stack([pa[sel],pd0[sel]])/tg['parallax']
    phase=(m-55306.)%365.25
    spring=(phase<90.)|(phase>275.)
    weights=np.where(spring,.5/spring.sum(),.5/(~spring).sum())
    assert spring.sum()==tt['n_spring'] and len(m)-spring.sum()==tt['n_fall']
    assert abs(m.mean()-tt['mean_mjd'])<1.e-7
    obs=np.column_stack([x[sel],y[sel]])
    ref=pd.read_csv(P/'blind_l1b_controls_loo.csv')
    assert len(ref)==37
    X=np.column_stack([np.ones(len(ref)),ref.xn,ref.yn])
    w=1/(ref.sem_a.to_numpy()**2+25.)
    Hat=X@np.linalg.pinv(X*np.sqrt(w[:,None]))*np.sqrt(w)
    op=np.linalg.pinv(X*np.sqrt(w[:,None]))[0]*np.sqrt(w)
    def plate(a,b):
        rr=(b-Hat@b)/(1.-np.diag(Hat)[:,None])
        active=ref.w1.between(9.5,12.2)
        assert active.sum()==22
        return weights@a-op@b,np.cov(rr[active].T)*(1.+tt['h_tgt'])
    data=ref[['ba','bd']].to_numpy()
    obs0,cov0=plate(obs,data)
    np.testing.assert_allclose(obs0,result['offset_wise_minus_gaia_mas'],atol=1.e-6)
    np.testing.assert_allclose(cov0,result['cov_primary_mas2'],atol=1.e-6)
    # Fix the constant 57935.625 in the frozen control code. J2017.5
    # is MJD 57936.375 TCB. Preserve the historical measurement as a check.
    dt=(Time(2017.5,format='jyear',scale='tcb').mjd-wc.MJD_J2017_5)/365.25
    assert abs(dt*365.25-.75)<1.e-9
    corrected,cov=plate(obs+pm*dt,data+ref[['pmra','pmdec']].to_numpy()*dt)
    cons=np.array(result['cov_conservative_boot84_mas2'])
    assert np.linalg.eigvalsh(cons-cov).min()>0.
    assert np.linalg.norm(corrected-obs0)<.35
    # Compress the visit operator to one epoch per sky pass. Do not
    # replace the decade of orbital motion by a single representative date.
    ids=np.r_[0,np.cumsum(np.diff(m[np.argsort(m)])>40.)][np.argsort(np.argsort(m))]
    yrs=Time(m,format='mjd',scale='utc').tcb.jyear-t.EPOCH
    wt=np.bincount(ids,weights=weights)
    epochs=np.bincount(ids,weights=yrs*weights)/wt
    assert len(epochs)==21 and abs(wt.sum()-1)<1.e-12
    assert np.max(abs(epochs[ids]-yrs))<.045
    # Predict the Gaia fit's absorbed position using the same AL model
    # as the parent orbital test, with the weighted Earth parallax factors.
    tr=pd.read_csv(t.AST)
    dates,ss,cc,ops=t.astrometry()
    gd=dates[:-1]
    np.testing.assert_allclose(gd,tr.t_yr.to_numpy())
    A=np.column_stack([ss,cc,tr.pf_al,gd*ss,gd*cc,-tr.cf_al])
    sig,Q,r,_=ops['p90']
    ast=np.linalg.pinv(A/sig[:,None])/sig
    f=weights@pf
    ep=weights@yrs
    proj=np.array([[1.,0.,f[0],ep,0.,0.],[0.,1.,f[1],0.,ep,0.]])
    M=proj@ast
    np.testing.assert_allclose(M@A,proj,atol=2.e-12)
    np.testing.assert_allclose(M@(r*sig),0.,atol=1.e-10)
    acov=(M*sig)@(M*sig).T
    assert np.sqrt(np.diag(acov)).max()<.2
    # Keep the small shared error already in the empirical residual
    # covariance. Also include a larger uncertainty stress below.
    print('Wise',obs0,corrected,'weighted epoch',ep+t.EPOCH,'Gaia fit sd',np.sqrt(np.diag(acov)),flush=True)
    return dict(original=obs0,offset=corrected,cov=cov,cons=cons,dof=result['dof_controls'],
        f1=result['effective_band_weights_blind_ctrl']['W1'],year=epochs,weight=wt,gaia=gd,
        op=M,h=ss,j=cc,acov=acov,grid_id=ids,all_year=yrs,all_w=weights,parallax_factor=f)

@lru_cache(None)
def eta(band):
    tab=pd.read_csv(P/'wise_psf_injection_response_grid.csv')
    u=tab.loc[tab.band==band].copy()
    u['low']=np.minimum(u.eta_plus,u.eta_minus)
    a=u.pivot(index='sep_as',columns='dW_mag',values='eta_plus')
    b=u.pivot(index='sep_as',columns='dW_mag',values='low')
    assert a.shape==b.shape==(13,8)
    return RegularGridInterpolator((a.index,a.columns),np.stack([a,b],axis=-1),bounds_error=True)

def wmag(m,law,extra=False):
    source=af.colors.calibration()
    age,col=af.colors.LAWS[law]
    data=source[source.age_gyr==age].sort_values('mass_msun')
    assert data.mass_msun.min()<=m.min()<=m.max()<=data.mass_msun.max()
    return [np.interp(m,data.mass_msun,data[f'd{b}_{col}'])for b in ['W1','W2']]

def factor(shift,a,which='cov',scale=1.,flip=False):
    v=a['offset']
    C=np.linalg.inv(a[which])
    dof=a['dof']
    t0=v@C@v
    q=(shift*(shift@C)).sum(axis=1)
    h=2*shift@(C@v)
    d=q-(np.abs(h)if flip else h)
    return (1+d/(dof*scale**2+t0))**(-.5*(dof+1.))

def predict(pop,law,full=False,diagnostic=False):
    a=calibration()
    epochs,wt=(a['all_year'],a['all_w'])if full else(a['year'],a['weight'])
    x,y=af.mo.xy(pop,epochs)
    gx,gy=af.mo.xy(pop,a['gaia'])
    rp=gx*a['h']+gy*a['j']
    across=gx*a['j']-gy*a['h']
    gflux=10**(-.4*pop.dg.to_numpy())[:,None]
    rh=np.hypot(x,y)/1000.
    m=pop.m2.to_numpy()
    mu=(pop.q.to_numpy()/(1+pop.q.to_numpy()))[:,None]
    W1,W2=wmag(m,law)
    # Any excursion outside the calibrated area means no WISE credit.
    active=(rh.min(axis=1)>=.15)&(rh.max(axis=1)<=1.35)&(np.minimum(W1,W2)>=2.)&(np.maximum(W1,W2)<=5.5)
    pulled=[]
    for mag,band in [(W1,'W1'),(W2,'W2')]:
        pt=np.stack([rh[active],np.broadcast_to(mag[active,None],rh[active].shape)],axis=-1)
        eff=eta(band)(pt)
        pulled.append(eff/(1.+10.**(.4*mag[active,None,None])))
    f1=a['f1']
    mean=pulled[0][:,:,0]*f1+pulled[1][:,:,0]*(1.-f1)
    low=np.minimum(pulled[0][:,:,1],pulled[1][:,:,1])
    # Deliberately weaken the PSF response and reddest color in the stress.
    low=low*10**(-.4*.25)
    def col(frac):
        u=(frac-mu[active])*wt
        return np.column_stack([(x[active]*u).sum(axis=1),(y[active]*u).sum(axis=1)])
    def fit(base):
        z=(base/(1.+base)-mu)*rp
        return (z[active]@a['op'].T)
    pure=fit(0.)
    light=fit(gflux)
    win=fit(gflux*np.exp(-.5*((rp/140.)**2+(across/350.)**2)))
    dmain=col(mean)-win
    dlo=col(low)
    ans=np.ones((len(pop),5))
    ans[active,0]=factor(dmain,a)
    ans[active,1]=factor(dmain,a,'cons')
    ans[active,2]=factor(dlo-win,a,'cons',1.25)
    ans[active,3]=np.maximum.reduce([factor(dlo-g,a,'cons',1.5,True)for g in [win,light,pure]])
    ans[active,4]=factor(dmain,{**a,'offset':a['original']})
    if diagnostic:
        d=np.zeros((len(pop),2));d[active]=dmain
        return ans,active,d
    assert np.isfinite(ans).all() and (ans>0).all()
    return ans,active


def measure(pop,law):
    b,meta=bc.measures(pop)
    y,active=predict(pop,law)
    u,v,h,w,old=y.T
    # One evaluation per measurement conditional on a common orbit,
    # primary mass, temperature scale, orientation and light ratios.
    # WISE astrometry uses different pixels from the WISE catalog SED
    # only to the extent that positions and flux are separable. Set
    # LR=1 as a sensitivity case. No secondary detection from XP or AF.
    return dict(check=b['splice'],check_loose=b['splice_relaxed'],
        fixed=b['splice']*u,unfixed=b['splice']*old,
        boot=b['splice']*v,loss10=b['splice10']*u,
        weak=b['splice_weak']*h,partial=b['splice']*(.5+.5*u),
        max_node=b['splice10_weak']*w,relaxed=b['splice_relaxed']*w,
        no_cf=b['no_cf']*u,no_outer=b['signed']*u,
        loose_al=b['splice_relaxed']*v,
        strong_lost=b['splice']*active,loose_lost=b['splice_relaxed']*active),meta

def simulate(law):
    checks=pd.read_csv(bc.D/('splice_'+law+'_weight.csv.gz'))
    r=[];d=[]
    for seed in eg.SEEDS:
        with patch.object(eg,'measures',lambda p:measure(p,law)):
            val,info=eg.runset(law,seed,eg.NEXP)
        a=checks.loc[checks.seed==seed].set_index('model')
        for k,orig in [('check','splice'),('check_loose','splice_relaxed')]:
            cols=[f'm{j:02d}'for j in range(40)]
            np.testing.assert_allclose(val.loc[val.model==k,cols].values[0],
                a.loc[orig,cols].to_numpy(float),atol=1.e-14,rtol=1.e-10)
        r.append(val);d.append(info)
        print(law,seed,'input and reference ok',flush=True)
    for label,x in [('weight',r),('info',d)]:
        t.table('../neowise/'+law+'_'+label+'.csv.gz',pd.concat(x,ignore_index=True))

def combine(laws):
    rows=[]
    pixels=ts.models()
    for law in laws:
        df=pd.read_csv(D/(law+'_weight.csv.gz'))
        z=[{k:v.filter(regex='^m[0-9]+$').to_numpy(float)for k,v in f.set_index('model').iterrows()}for seed,f in df.groupby('seed')]
        assert len(z)==len(eg.SEEDS)
        fl.odds.spectra.cache_clear()
        rows+=fl.summarize(law,z)
        with patch.object(fl.odds,'grids',ts.pix.pixel_grids),patch.object(fl.odds,'reference',lambda:pixels):
            fl.odds.spectra.cache_clear()
            rows+=fl.summarize(law,z)
        fl.odds.spectra.cache_clear()
    c=pd.DataFrame(rows)
    chk=c[c.metric.isin(['check','check_loose'])].copy()
    chk['metric']=chk.metric.map(dict(check='splice',check_loose='splice_relaxed'))
    a=pd.read_csv(bc.D/'splice_scores.csv.gz')
    check=chk.merge(a,on=['law','population','pipeline','metric'],validate='one_to_one')
    assert len(check)==len(chk)
    np.testing.assert_allclose(check.FPP_x,check.FPP_y,atol=2.e-12,rtol=1.e-9)
    show=c.query("law=='a5' and population=='original' and pipeline in ['primary','horne-flat','flat','pdc','horne']")
    print((100.*show.pivot(index='metric',columns='pipeline',values='FPP')).round(4).to_string(),flush=True)
    if laws==eg.LAWS:t.table('../neowise/scores.csv.gz',c)

def check():
    p=af.newpop(11,596183,'a5')
    small,ok,d=predict(p,'a5',diagnostic=True)
    full,ok2,g=predict(p,'a5',full=True,diagnostic=True)
    # Exact 233-epoch orbital mean vs 21 scan-pass centers.
    same=ok&ok2
    delta=np.max(np.linalg.norm(d[same]-g[same],axis=1))
    print('pass approximation, n=',same.sum(),'max mas',delta,'boundary changes',np.sum(ok!=ok2),flush=True)
    assert same.sum()>=200 and delta<.005 and np.sum(ok!=ok2)<=1
    a=calibration()
    s={k:np.asarray(v).tolist()for k,v in a.items()if k in ('offset','cov','cons','dof','weight','year','f1','original','parallax_factor','acov')}
    s.update(star=TARGET,n_test=len(p),n_active=int(ok.sum()),max_difference_mas=delta,
             mean_epoch_tcb=t.EPOCH+float(a['weight']@a['year']))
    t.put(D/'calibration.json',(json.dumps(s,indent=1)+'\n').encode())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    D.mkdir(exist_ok=True)
    check()
    laws=sys.argv[2:] or eg.LAWS
    if sys.argv[1] in ('all','simulate'):
        for law in laws:simulate(law)
    if sys.argv[1] in ('all','combine'):combine(laws)

