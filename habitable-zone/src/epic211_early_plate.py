"""Measure the differential, two-axis orbital response in older WFCAM exposures.

Retrospective. Uses the archived detector fits of wfcam06, on the original
chips, and checks the out-of-star positions before estimating any orbital
likelihood. The published offsets used an epoch displaced by 0.25 day. Fix
both the target and the plate, preserving the earlier reference fit.
"""
import json,sys,importlib.util,math,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from scipy.ndimage import shift
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
W=ROOT/'wfcam06'
B=ROOT/'reports/epic211904757/validation/early_plate'
TARGET=660995883467817472
BANDS=('K06','J09','Z06')
DMS=np.array([1.5,2.,2.5,3.,3.5,4.,4.5,5.,5.5,6.,7.,8.])
RAD=np.array([0.,.02,.04,.06,.08,.1,.12,.15,.2,.25,.3,.35,.4,.5,.6,.7,.8,1.])
ANGLES=np.arange(0.,360.,30.)
def script():
    src=W/'scripts/08_unblind_target_and_injections.py'
    spec=importlib.util.spec_from_file_location('ukirt06_detector',src)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
u=script()
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def obj(f):return json.loads((W/f).read_bytes())
def post(p,b):
    p=B/p;B.mkdir(exist_ok=True)
    if p.exists():assert p.read_bytes()==b,p
    else:
        with p.open('xb')as g:g.write(b)
    print(p.name,len(b),sha(p),flush=True)
def tab(p,a):
    import gzip
    z=a.to_csv(index=False,float_format='%.13g').encode()
    post(p,gzip.compress(z,mtime=0)if p.endswith('.gz')else z)
@lru_cache(None)
def inputs():
    files=['raw_meta/wsa_fits_header_receipts.json','results/control_calibration_summary.json',
        'results/target_unblind_summary.json','data/cam2_frozen_catalog.csv','data/target_sealed_stamps_f32.npz',
        'data/nontarget_control_stamps_f32.npz','results/calibrated_nontarget_models.npz',
        'scripts/wfcam06_core.py','scripts/08_unblind_target_and_injections.py']
    files+=['results/controls_astrom_loo_'+b+'.csv'for b in BANDS]
    receipt={x:sha(W/x)for x in files}
    cat=pd.read_csv(W/files[3]).set_index('source_id')
    assert cat.index.is_unique and cat.loc[TARGET].role=='TARGET_BLIND' and (cat.ast_src=='DR4').all()
    assert (cat.mjd_ref==57936.125).all()
    return obj(files[0]),obj(files[1]),obj(files[2]),cat,receipt

class Image:
    def __init__(self,band):
        rec,cal,prev,cat,_=inputs()
        self.band=band
        info=rec['frames'][band]
        self.date=Time(info['mjd_obs'],format='mjd',scale='utc')
        self.shape=tuple(info['shape'])
        self.wcs=u.build_wcs_from_hdr(info['headers'],self.shape)
        self.gain=float(info['headers'].get('GAIN')or 4.5)
        self.pol=cal['chromatic_astrometry_calibration'][band]
        self.original=prev['chromatic_astrometry_target'][band]
        self.ctrl=pd.read_csv(W/'results'/f'controls_astrom_loo_{band}.csv').set_index('source_id')
        assert self.ctrl.index.is_unique and TARGET not in self.ctrl.index
        self.k=band=='K06'
        self.sky=(20.,32.)if self.k else (10.,17.)
        self.flux_r=12. if self.k else 7.
        n=20 if self.k else 10
        i=rec['target_origins_wcs_only'][band]
        self.x0=i['x0_full_0idx']+n;self.y0=i['y0_full_0idx']+n
        self.xw=i['x_wcs_stamp_0idx']-n;self.yw=i['y_wcs_stamp_0idx']-n
        x0=self.x0+self.xw;y0=self.y0+self.yw
        self.jac=u.local_wcs_jacobian(self.wcs,x0,y0)
        self.st=np.load(W/'data/target_sealed_stamps_f32.npz')[band][n:-n,n:-n].copy()
        if self.k:
            reg=cal['k06_psf_calibration']['frozen_reg']
            a=np.load(W/'results/calibrated_nontarget_models.npz')
            self.rmap=dict(rmap=a['rmap_k'],half_pix=14,oversamp=2,step=.5)
            self.jitter=dict(dx_jit_fix=a['dx_jit_med'],dy_jit_fix=a['dy_jit_med'],amp_ratio_fix=a['ar_jit_med'])
        else:reg=self.pol['psf_reg']
        self.params=u.predict_shape_from_reg(reg,x0,y0,float(cat.loc[TARGET].bp_rp))
        self.base=self.fit(self.st)
        self.zero=self.xy(self.base)
        self.off=np.array([self.base['xc_free'],self.base['yc_free']]) if self.k else self.zero.copy()
        y,x=np.indices(self.st.shape)
        bg=u.estimate_sky_and_noise(self.st,*self.sky)[0]
        self.F=float(np.sum((self.st-bg)[np.hypot(x-self.off[0],y-self.off[1])<=self.flux_r]))
        self.mid=(np.array(self.st.shape[::-1])-1.)/2.
    def fit(self,st,dp=(1.,0.)):
        if self.k:
            return u.fit_hybrid_single_and_binary_4sub(st,self.x0,self.y0,self.xw,self.yw,self.params,
                self.rmap,gain=self.gain,grid_dpix=[tuple(dp)],**self.jitter)
        return u.fit_hybrid_single_and_binary_1lat(st,self.xw,self.yw,self.params,None,r_fit=8.,gain=self.gain,sky_r=self.sky)
    def xy(self,r):
        return np.array([r['xc_fix'],r['yc_fix']] if self.k else [r['xc'],r['yc']])
    def template(self,source):
        assert source in self.ctrl.index
        key=self.band+'_'+str(source)
        orig=inputs()[0]['control_origins'][key]
        a=np.load(W/'data/nontarget_control_stamps_f32.npz')[key]
        assert a.shape==self.st.shape
        args=[a,orig['x_wcs_stamp_0idx'],orig['y_wcs_stamp_0idx']]
        if self.k:
            args[1:1]=[orig['x0_full_0idx'],orig['y0_full_0idx']]
            r=u.fit_4sublattice_moffat(*args,r_fit=14.,gain=self.gain,sky_r=self.sky)
        else:r=u.fit_single_moffat(*args,r_fit=8.,gain=self.gain,sky_r=self.sky)
        return u.build_emp_inj_template(a,r['xc'],r['yc'],self.sky,r_zero=18. if self.k else 9.,r_flux=self.flux_r)
    def measure(self):
        cat=inputs()[3]
        targ=cat.loc[TARGET]
        c=self.ctrl
        sr=cat.loc[c.index]
        xp,yp=np.array([self.x0,self.y0])+self.zero
        x=2.*xp/self.shape[1]-1.;y=2.*yp/self.shape[0]-1.
        sky=np.array(self.wcs.all_pix2world(xp,yp,0))
        xp0=Time(2017.5,format='jyear',scale='tcb').mjd
        assert abs(xp0-57936.375)<1.e-10
        def pred(s,old):
            m=self.date.mjd if old else self.date.tcb.mjd
            a,b,g,h=u.propagate_gaia_with_parallax(s.ra_ref,s.dec_ref,s.pmra,s.pmdec,s.parallax,
                s.mjd_ref if old else xp0,m)
            return np.array([a,b]),np.array([g,h])/s.parallax
        def shift(s):
            a,f=pred(s,False);b,_=pred(s,True)
            return (b-a)*3600000.*np.array([np.cos(np.radians(a[1])),1.])
        ga,_=pred(targ,True)
        _,pf=pred(targ,False)
        orig=(sky-ga)*3600000.*np.array([np.cos(np.radians(ga[1])),1.])
        target=orig+shift(targ)
        old=c[['dra_raw_mas','ddec_raw_mas']].to_numpy()
        new=old+np.array([shift(s) for s in sr.itertuples()])
        label=self.pol['primary_plate']
        p=self.pol['plates'][label]
        s=self.original['variants'][label]
        X=u.poly_design_matrix(c.xn.to_numpy(),c.yn.to_numpy(),p['degree'])
        pt=u.poly_design_matrix(np.array([x]),np.array([y]),p['degree'])[0]
        def solve(z,q):
            f=u.fit_wls_plate_loo(X,*z.T,c.s_ea_mas.to_numpy(),c.s_no_mas.to_numpy())
            return q-np.array([pt@f['beta_ea'],pt@f['beta_no']]),np.stack([f['loo_ea'],f['loo_no']],axis=1)
        before,res=solve(old,orig)
        np.testing.assert_allclose(before,[s['dra_mas'],s['ddec_mas']],atol=.0051)
        np.testing.assert_allclose(res,c[['loo_ea_primary','loo_no_primary']].to_numpy(),atol=1.e-6)
        after,rnew=solve(new,target)
        assert np.linalg.norm(before-after)<.2
        return dict(band=self.band,epoch=self.date.tcb.jyear,pf=pf.tolist(),published=before.tolist(),
            value=after.tolist(),cov=s['cov'],boot=s['cov_b84'],n=len(c),dof=s['dof'],plate=label),pd.DataFrame(
            rnew,index=c.index,columns=[self.band+'_e',self.band+'_n'])
def calibrate():
    q={};rows=[]
    for b in BANDS:
        v,r=Image(b).measure()
        q[b]=v;rows.append(r)
        print(b,v['n'],v['value'],flush=True)
    d=pd.concat(rows,axis=1).dropna().sort_index()
    print('matched',len(d),'rho',np.round(d.corr().values,2),flush=True)
    tab('matched_controls.csv',d.reset_index())
    a=dict(inputs=inputs()[-1],target=TARGET,matched=len(d),solutions=q)
    post('plate.json',(json.dumps(a,indent=2)+'\n').encode())
if __name__=='__main__' and sys.argv[1]=='calibrate':calibrate()


def inject(b,demo=False):
    """Noiseless differential gain, raw background and real residuals retained.

    Compare alternate empirical templates. Both signs are evaluated, not
    averaged. A displacement measured at zero separation is left in the fit.
    """
    im=Image(b)
    out=[]
    stars=[659494740858299264,660996708101538176 if b!='Z06' else 659493675706526848]
    for sid in stars:
        tm=im.template(sid)
        for sep in RAD if not demo else [0.,.12,.50]:
            for pa in (ANGLES if not demo else [0.,90.]) if sep>0 else [0.]:
                dp=np.asarray(u.sky_offset_to_dpix(im.jac,sep,pa))
                s=shift(tm,shift=(im.off+dp-im.mid)[::-1],order=3,mode='constant',cval=0.)
                for dm in DMS if not demo else [2.,5.,8.]:
                    for sign in (1,-1):
                        frac=10**(-.4*dm)*sign
                        img=im.st+im.F*s*frac
                        pos=im.xy(im.fit(img))
                        dpred=im.jac@(pos-im.zero)*1.e3
                        x,y=dpred
                        assert np.isfinite(dpred).all()
                        out.append((b,sid,sep,pa,dm,sign,x,y,1000.*sep*frac/(1.+frac)))
            if not demo and sep in (0.,.12,.5,1.):print(b,sid,sep,len(out),flush=True)
    d=pd.DataFrame(out,columns='band source_id sep pa dm sign x y ideal'.split())
    phi=np.radians(d.pa.to_numpy())
    d['along']=np.sin(phi)*d.x+np.cos(phi)*d.y
    d['across']=np.cos(phi)*d.x-np.sin(phi)*d.y
    d['gain']=d.along/d.ideal.replace(0,np.nan)
    if demo:
        print(b,d.groupby('sep')[['x','y','gain']].median().round(3).to_dict())
    else:
        assert len(d)==2*(1+(len(RAD)-1)*len(ANGLES))*2*len(DMS)
        tab('gain_'+b+'.csv.gz',d)
    return d

if __name__=='__main__':
    assert __debug__
    if sys.argv[1] in ('demo','inject'):
        for b in sys.argv[2:]or BANDS:inject(b,sys.argv[1]=='demo')

