"""Single-population orbital consistency test for EPIC 211904757.

Joint masking, never a product of marginal Gaia non-detection probabilities.
The shape and position tests use many of the same CCD windows. Real masks
apply to the same orbit at actual observation times. Separation units in
the simulated catalog are mas. Priors, resolution and missed-detection
fractions are inputs and are varied. This companion calculation supplements
the separate native TRICERATOPS runs.
"""
from pathlib import Path
import numpy as np, pandas as pd, hashlib, sys,json
from scipy.special import logsumexp,betaln
M=.323295
MINQ=.1/M
SIZE=160
TOP=Path(__file__).resolve().parents[1]
BASE=TOP/'reports/epic211904757'
V=BASE/'validation'
IM=BASE/'gaia_images'
CACHE=Path('external_pixels/211904757/optical/field/motion')
D=V/'orbits'
SEEDS=[(17,4761251)]
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(n=17,seed=4761251):
    key=f'{n}_{seed}'
    x=pd.read_parquet(CACHE/f'sample_{key}.parquet')
    assert len(x)==2**n and np.array_equal(x.i,np.arange(2**n))
    assert x.q.min()>=MINQ and x.q.max()<=1. and x.e.min()>0 and x.e.max()<=.9
    for lab in ('base','weak','blend','negative'):
        v=pd.read_parquet(CACHE/f'paths_{lab}_{key}_1_0.parquet')
        ids=x.need_af if lab!='negative'else x.need_af&(x.i%16==0)
        assert np.array_equal(x.i[ids],v.i) and np.isfinite(v).all().all()
        x=x.join(v.set_index('i').add_prefix(lab+'_'),on='i',how='left',validate='one_to_one')
    x['seed']=seed
    return x
def bound_cfht():
    # Deliberately require all finite grid injections to pass, including
    # all position angles, model perturbations and both flux conventions.
    t=pd.read_csv(IM/'cfht/contrast.csv')
    a=t.pivot(index='sep',columns='delta_i',values='worst_strict')
    good=np.cumprod((a.values==1).astype(int),axis=1)
    lim=np.where(good,a.columns.to_numpy()[None,:],-1.).max(axis=1)
    dr=pd.Series(lim,index=a.index)
    old=pd.read_csv(TOP/'image211/outputs/contrast_curves_full_table.csv')
    old=old.loc[old.band!='K'].set_index('sep_arcsec')
    outer=old.injrec90_mawet_5sig_unmasked.dropna()
    low=old.injrec90_5sig_emp.dropna()
    def contour(x):
        t=x.sort_index()
        assert t.index.is_unique
        return t.iloc[::-1].cummin().iloc[::-1]
    return contour(pd.concat([dr,outer[outer.index>dr.index.max()]])),contour(pd.concat([low[low.index<outer.index.min()],outer]))
def limit(rad,curve):
    # Lower step with no sensitivity assigned below the tested inner radius.
    # Wide field here is restricted to projected < 15 arcsec in the image.
    x=rad/1000.
    k=np.searchsorted(curve.index.to_numpy(),x,side='right')
    return np.where(x<=15.,np.r_[-10.,curve.to_numpy()][k],-10.)
def af(t,key,h=30.,hhalf=5.,scale=1.):
    col=lambda k:t[key+'_'+k].to_numpy()
    return ((col('inject')*scale>=h)&(col('early')*scale>=hhalf)&(col('late')*scale>=hhalf)
            &(np.abs(col('data'))<h))
def diagnostics(t):
    curves=bound_cfht()
    rho=np.minimum(t.r2007,t.b_r2007).to_numpy()
    dg=np.maximum(t.dg,t.blend_dg).to_numpy()
    out={}
    # A resolved companion beyond 15 arcsec has to be in the independent
    # optical/Gaia catalog audit. For conservative normalization define the
    # unresolved-host problem within 15 arcsec at the CFHT epoch and retain
    # the independent test for actual resolved neighbors in the K2 field.
    outside=(rho>15000.)
    dmin=t.best_astro.to_numpy()
    fast=t.dchi_nominal.to_numpy()>=25.
    ast=dmin>=36.
    base=af(t,'base')
    weak=af(t,'weak',45)&af(t,'blend',45)&af(t,'base',45)
    core=af(t,'base',30)&af(t,'weak',30)&af(t,'blend',30)
    vis=limit(t.r2007,curves[0])>=t.dg.to_numpy()
    hard=limit(rho,curves[0])>=dg*1.15+.35
    old=limit(rho,curves[1])>=dg*1.15+.35
    def add(k,astrom,windows,seeing):
        out[k]=pd.DataFrame(dict(astrom=astrom,windows=windows,seeing=seeing,outside=outside),index=t.index)
    add('nominal',fast,base,vis)
    add('joint',ast,core,hard)
    add('strict',ast,weak,hard)
    add('old-psf',ast,weak,old)
    add('half-response',ast,af(t,'weak',45,5,.5)&af(t,'blend',45,5,.5)&af(t,'base',45,5,.5),hard)
    add('no-astrometry',False,weak,hard)  # missing AF tracks count as undetected
    add('no-AF',ast,False,hard)
    add('no-CFHT',ast,weak,False)
    add('coarse',ast,weak,limit(rho,curves[0])>=dg*1.15+1.0)
    return out
def dfdlog(x,close):
    # Differentiate the implemented low-mass companion-rate prior.
    # The official code overwrites the central mass with 1 Msun for the
    # period conversion in this branch. Retain that as a distinct option.
    slope=.078-.039-.018*.7
    val=np.select([(x>=3.4)&(x<5.5),(x>=5.5)&(x<8)],
                  [.039+.018*.7+slope*(.47619*x-.952381),.078*17.3566*.3*np.exp(-.3*x)],0.)
    if close:
        val+=np.select([(x>=1.)&(x<2.),(x>=2.)&(x<3.4)],
                       [.020+(.039-.020-.018*.7)*(x-1),.039+.018*(x-2.7)],0.)
    return val
def prior(t,how='physical',ecc='uniform',close='suppressed'):
    a=t.a.to_numpy(); q=t.q.to_numpy();e=t.e.to_numpy()
    p={'physical':t.p.to_numpy(),'package':a**1.5,'blend':t.blend_p.to_numpy(),'primary':np.sqrt(a**3/M)}[how]
    u=np.log10(p*365.25)
    w=(.65+.35*M)*1.5*np.log10(4500./.15)*dfdlog(u,close!='suppressed')
    if ecc=='thermal':w*=2*e/.9
    elif ecc=='beta':
        from scipy.special import betainc
        aa,bb=.867,3.03
        w*=.9*np.exp((aa-1.)*np.log(e)+(bb-1.)*np.log1p(-e)-betaln(aa,bb))/betainc(aa,bb,.9)
    elif ecc=='low':w*=3*(e<=.30)
    else:assert ecc=='uniform'
    if close in ['stable','smooth','pericenter']:
        # Holman & Wiegert (1999) prograde circumsecondary circular estimate.
        # Outside the fit in e, allow marginal, non-crossing systems.
        mu=1./(1.+q)
        ap=(q*M*(26.67152436/365.25)**2)**(1./3.)
        crit=.464-.380*mu-.631*e+.586*mu*e+.150*e*e-.198*mu*e*e
        allow=np.where(e<.8,ap<a*crit,ap<.4*a*(1-e))
        if close=='pericenter':allow=ap<.5*a*(1-e)
        w*=allow
        if close=='smooth':
            w*=np.interp(np.log10(a),[-1.,0.,1.,2.],[0.,.05,.20,1.])
    elif close=='molusc':w*=a*(1.-e)>10.
    else:assert close in ('suppressed','all')
    return w
def qpdf(q):
    amp=1.+.05/.95*(1.-.3**.05)/(1.-.95**.05)
    num=(1.-MINQ**.05 + (amp-1.)*(1.-.95**.05))/.05
    return q**(-.95)*np.where(q>=.95,amp,1.)*(1.-MINQ)/num
def qrate(t,w,nq=40):
    # The mass prior is already in the transit calculation. Average over
    # a,e and angles at fixed q only. Translate the coverage array to the
    # finer transit-integrand grid. Never replace an empty bin with zero.
    q=t.q.to_numpy()
    i=np.clip((q*nq).astype(int),0,nq-1)
    y=np.bincount(i,weights=w,minlength=nq);c=np.bincount(i,minlength=nq)
    u=np.flatnonzero(c>0)
    r=y[u]/c[u]
    return np.interp((np.arange(SIZE)+.5)/SIZE,(u+.5)/nq,r)
def mask(g,miss=0.,targeted=0.,outer=0.):
    # One test of one physical orbit. A bounded fraction of apparent
    # rejections may be wrong. No joint likelihoods are multiplied.
    a=g.astrom.to_numpy();h=g.windows.to_numpy();s=g.seeing.to_numpy()
    return np.where(g.outside,outer,np.where(a|h|s,np.where(a,miss,max(miss,targeted)),1.))
def rate(t,g,**p):
    kwargs={k:p[k] for k in ('how','ecc','close') if k in p}
    margs={k:p[k] for k in ('miss','targeted','outer') if k in p}
    w=prior(t,**kwargs)
    return qrate(t,w*mask(g,**margs),p.get('bins',40)),np.mean(w*qpdf(t.q.to_numpy())*mask(g,**margs))
def summarize_orbits(t,d):
    D.mkdir(parents=True,exist_ok=True)
    rows=[];cc=[]
    edges=[.15,.5,1.,2.,3.6,5.,8.,10.,15.,20.,30.,40.,55.,70.,85.,100.,150.,200.,300.,500.,1250.,4500.]
    for key,g in d.items():
        miss=mask(g);w=prior(t)*qpdf(t.q.to_numpy())
        for lo,hi in zip(edges,edges[1:]):
            ix=(t.a>=lo)&(t.a<hi)
            sel=g.loc[ix]
            rows.append(dict(test=key,lo=lo,hi=hi,n=int(ix.sum()),**sel.sum().to_dict(),
                       missed=int(miss[ix].sum()),prior=w[ix].sum()/len(t),remaining=(w[ix]*miss[ix]).sum()/len(t)))
        y,x=rate(t,g);cc.append(dict(test=key,missed=int(miss.sum()),prior=w.mean(),remaining=x,ratio=x/w.mean()))
    pd.DataFrame(rows).to_csv(D/'by_separation.csv',index=False)
    pd.DataFrame(cc).to_csv(D/'census.csv',index=False)
    c4,c5=bound_cfht()
    pd.concat({'hardened':c4,'original':c5},axis=1).rename_axis('arcsec').to_csv(D/'cfht.csv')
    print(pd.DataFrame(cc).round(6).to_string(index=False))
    neg=t[t.negative_inject.notna()]
    print('paired signs',len(neg),af(neg,'base').sum(),af(neg,'negative').sum())
if __name__=='__main__':
    t=pd.concat([read(*i)for i in SEEDS],ignore_index=True)
    summarize_orbits(t,diagnostics(t))
