"""Stress test with unmodified LEO-Vetter 1.2.0 flux metrics.
Keep the coverage rules even for predictable problems with interrupted data.
Pixel localization is handled separately in hip_prf and hip_prf_check.
"""
from hip_groundcheck import BODIES
from hip_phot import *
from hip_fast import fetch
from leo_vetter.main import TCELightCurve
from leo_vetter.thresholds import check_thresholds
import time,sys,contextlib,io
TAU=.0756*.958/.838**(1/3.)
DST=OUT/'leo'
DST.mkdir(exist_ok=True)
STAR=dict(rad=.958,e_rad=.039,mass=.838,e_mass=.042,rho=.838/.958**3,Teff=5613.,e_Teff=113.,u1=.319,u2=.265)
def series(sec,source):
    if sec==97 and source=='hybrid':
        with np.load(fetch(97)) as z:
            cad=z['CADENCENO'].astype('i8')
            gg=(cad-cad[0])//6
            t,f,e=(z[k].astype('f8')for k in ('TIME','PDCSAP_FLUX','PDCSAP_FLUX_ERR'))
            ok=(z['QUALITY']==0)&np.isfinite(t+f+e)&(f>0)&(e>0)
            count=np.bincount(gg,weights=ok)
            k=count>=3
            def add(x):
                return np.bincount(gg,weights=np.where(ok,x,0.))
            d=np.maximum(1.,count)
            return add(t)/d,add(f)/d,np.sqrt(add(e*e))/d,k
    z=native(sec)
    t,f,e=(z[k].astype('f8')for k in ('TIME','PDCSAP_FLUX','PDCSAP_FLUX_ERR'))
    return t,f,e,(z['QUALITY']==0)&np.isfinite(t+f+e)&(f>0)&(e>0)
def sample(sec,source,case,body,nb,inject=False,override=None):
    t,f,e,ok=series(sec,source) if override is None else override
    if inject:
        # Change the modeled signal amplitude at this ephemeris, keeping the same time window.
        p,q,k,b,h=BODIES['outer']
        dt=delta(t[ok],p,q)
        a=transit(dt,p,k,b,h/24.,.32,.265)/1.e6
        a[abs(dt)>0.3]=0.
        f[ok]=f[ok]/(1.+a)*(1.+a*float(inject))
    omit=np.zeros(len(t),bool)
    other=np.zeros(len(t),bool)
    if case=='box':
        for r in signals(HIP).itertuples():
            other|=shape_k(t,r,TAU,ratio=1.65)
        omit=other
    else:
        for name,(p,q,k,b,h) in BODIES.items():
            w=abs(delta(t,p,q))<.81*h/24.
            if name!=body:other|=w
            if case!='open' or name!=body:omit|=w
    y,m=flatten(t,f,ok,15.*TAU if case!='wide' else 2.,omit)
    m&=~other
    if case in ('local','local2') and sec!=3:
        # Fit only non-transit points. Retain the original flattening outside this local test.
        p,q,k,b,h=BODIES[body]
        x=delta(t,p,q)
        use=m&(abs(x)<.62)
        pieces=np.cumsum(np.r_[0,np.diff(t[use])>.25])
        ix=np.flatnonzero(use)[np.isin(pieces,np.unique(pieces[abs(x[use])<.14]))]
        if len(ix):
            X=np.column_stack([x[ix]**d for d in range(3 if case=='local2' else 2)])
            w=1./e[ix]
            ref=(abs(x[ix])>.16)
            if ref.sum()>=20:
                w=w/w[ref].mean()
                est=np.linalg.lstsq(X[ref]*w[ref,None],f[ix[ref]]*w[ref],rcond=None)[0]
                new=f[ix]/(X@est)-1.
                taper=np.clip((.62-abs(x[ix]))/.11,0.,1.)
                y[ix]=y[ix]+taper*(new-y[ix])
    idx=np.flatnonzero(m)
    group=idx//nb
    count=np.bincount(group)
    keep=count>=max(1,nb//2)
    def tot(x):return np.bincount(group,weights=x[idx])[keep]
    n=count[keep]
    flux=tot(y)/n
    raw=tot(f)/n/np.median(f[m])
    sig=np.bincount(group,weights=((1.+y[idx])*e[idx]/f[idx])**2)[keep]**.5/n
    md=mad(flux)
    if case=='box':
        flux=np.clip(flux,-9.*md,9.*md)
        sig=md*np.sqrt(nb/n)
    return np.column_stack([tot(t)/n,raw,1.+flux-np.average(flux,weights=n),sig,np.full(len(n),sec)])
def measure(source='primary',case='mask',body='outer',nb=6,inject=False,verbose=False):
    name='_'.join([source,case,body,str(nb)]+([str(inject)] if inject else []))
    print('start',name,time.time(),flush=True)
    a=np.vstack([sample(sec,source,case,body,nb,inject=inject) for sec in SEC])
    t,raw,flux,err,sec=a.T
    assert np.isfinite(a).all() and np.min(np.diff(t))>0
    if case=='box':
        p,q,d=40.75389187000777,4275.9180727,.2642924245785199
        assert len(t)==13480
    else:
        p,q,k,b,h=BODIES[body];d=h/24.
    tl=TCELightCurve(HIP,t,raw,flux,err,p,q,d,planetno={'outer':3,'b':1,'c':2,'s':4}[body])
    fp=io.StringIO();fa=io.StringIO()
    tl.compute_flux_metrics(STAR,verbose=verbose)
    with contextlib.redirect_stdout(fa):f1=check_thresholds(tl.metrics,'FA',verbose=True)
    with contextlib.redirect_stdout(fp):f2=check_thresholds(tl.metrics,'FP',verbose=True)
    row=dict(run=name,source=source,mode=case,body=body,nb=nb,inject=inject,FA=int(f1),FP=int(f2),
             fa_details=' | '.join(fa.getvalue().strip().splitlines()),fp_details=' | '.join(fp.getvalue().strip().splitlines()),
             **tl.metrics)
    fr=pd.DataFrame([row]);fr.to_csv(DST/(name+'.csv'),index=False)
    sel=pd.DataFrame(dict(run=name,cycle=tl.tran_epochs,SES=tl.SES,rubble=tl.rubble,chases=tl.chases,redchi=tl.redchi2))
    sel.to_csv(DST/(name+'_individual.csv'),index=False)
    print(name,'results',row['fa_details'],row['fp_details'],'MES',round(row['MES'],2),
          'valid',row['new_N_transit'],row['N_transit'],'gaps',row['N_gap_2.0'],flush=True)
    print('rubble',np.round(tl.rubble,3),flush=True)
    return fr,sel
def merge():
    for typ in ['individual','summary']:
        files=[p for p in DST.glob('*.csv') if p.stem.endswith('_individual')==(typ=='individual')]
        pd.concat([pd.read_csv(p)for p in sorted(files)],ignore_index=True).to_csv(OUT/f'leo_{typ}.csv',index=False)
if __name__=='__main__':
    for opt in sys.argv[1:]:
        if opt=='collect':merge()
        else:
            source,case,body,nb,*etc=opt.split(':')
            measure(source,case,body,int(nb),*(etc or [False]))
    if not sys.argv[1:]:merge()

