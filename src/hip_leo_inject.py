"""How often does a truly equal injected depth fail LEO-Vetter on these windows?
This is a diagnostic of the odd/even discrepancy at a fixed period, *not* an FPP.
"""
from hip_leo import *
from hip_control_stacks import readone,fast_lc
from hip_control_more import cpath,COUT
from hip_groundcheck import shape
from celerite2 import GaussianProcess,terms
from scipy.special import ndtr
from leo_vetter import oddeven
DEST=OUT/'leo_experiment'
DEST.mkdir(exist_ok=True)
P,Q,_,_,H=BODIES['outer']
N=6
def build(sec):
    t,f,e,ok=series(sec,'hybrid')
    x=delta(t,P,Q)
    fit=(abs(x)<1.19)&ok
    ix=np.flatnonzero(fit)
    # Same target timestamps, flags, and errors, leave far-away fluxes untouched.
    g=shape(t[ix],'outer',exp=120.)
    q=np.nanmedian(f[ix][abs(x[ix])>.2])
    sigma=e[ix]/q
    w=np.clip((1.19-abs(x[ix]))/.16,0.,1.)
    gp=GaussianProcess(terms.Matern32Term(sigma=75.e-6,rho=1.5/24.))
    gp.compute(t[ix]-np.min(t[ix]),yerr=sigma)
    bank=[]
    if sec==97:
        a=fast_lc(97)
        st=(a['CADENCENO'].astype('i8')-a['CADENCENO'][0])//6
        start=a['CADENCENO'][0]
        cand=sorted(int(p.stem) for p in (IN/'controls_more'/'97').glob('*.npz'))
    else:
        start=native(sec)['CADENCENO'][0]
        cand=sorted(int(p.stem) for p in (IN/'controls'/str(sec)).glob('*.npz'))
        assert np.array_equal(native(sec)['CADENCENO']-start,np.arange(len(t)))
    for tic in cand:
        a=readone(sec,tic,sec==97)
        v=a['PDCSAP_FLUX'].astype(float)
        ct=a['CADENCENO'].astype('i8')
        good=(a['QUALITY']==0)&np.isfinite(v)&(v>0)
        if sec==97:
            gg=(ct-start)//6
            count=np.bincount(gg[good],minlength=len(t))
            flux=np.bincount(gg[good],weights=v[good],minlength=len(t))/np.maximum(1,count)
            take=np.where(count[ix]>=3,flux[ix],np.nan)
        else:
            flux=np.full(len(t),np.nan)
            flux[ct[good]-start]=v[good]
            take=flux[ix]
        sel=np.isfinite(take)
        if sel.mean()<.93 or sel[g>.25].mean()<.93:continue
        r=take/np.nanmedian(take)-1.
        sd=mad(np.diff(r[sel]))/np.sqrt(2.)
        if not .00012<sd<.004 or mad(r[sel])>sd*2.5:continue
        # Interpolate rare missing samples only. Renormalize to the target's white scale.
        z=np.interp(ix,ix[sel],np.clip(r[sel],-7.*sd,7.*sd))/sd*sigma
        bank.append((tic,z))
    print(sec,len(ix),'controls',len(bank),'median err',round(np.median(sigma)*1e6,1),flush=True)
    def create(rng,kind):
        src=0
        if kind=='data':return (t,f,e,ok),src
        if kind=='target_noise':noise=gp.dot_tril(rng.standard_normal(len(ix)))
        elif kind=='control':
            src,noise=bank[rng.integers(len(bank))]
        elif kind=='white':noise=rng.normal(size=len(ix))*sigma
        elif kind=='clean':noise=np.zeros(len(ix))
        else:raise ValueError(kind)
        ff=f.copy()
        ff[ix]=w*q*(1.+noise)*(1.-811.e-6*g)+(1.-w)*f[ix]
        return (t,ff,e,ok),src
    return create
def box(a):
    # Exact LEO box depths. Use actual target error later for the comparison of
    # depth differences, or run all original metrics to remeasure those errors.
    t,y,s=a[:,0],a[:,2],a[:,3]
    h=abs(delta(t,P,Q))*24/H
    mask=h<.5
    n=np.rint((t-Q)/P).astype(int)
    w=1./s**2
    def mean(c):return np.average(y[c],weights=w[c])
    zpt=mean(h>=1.)
    b0,b1=[(zpt-mean(mask&(n%2==i)))*1.e6 for i in [0,1]]
    stats={'depth0':b0,'depth1':b1,'delta':b0-b1}
    for sec in [30,97,107,108]:
        m=mask&(a[:,4]==sec)
        stats['dep'+str(sec)]=(zpt-mean(m))*1.e6
    return stats
def full(a):
    t,raw,f,err,sec=a.T
    vet=TCELightCurve(HIP,t,raw,f,err,P,Q,H/24.,planetno=3)
    stream=io.StringIO()
    with contextlib.redirect_stdout(stream),np.errstate(divide='ignore',invalid='ignore'):
        vet.compute_flux_metrics(STAR,verbose=False)
    d=vet.metrics
    problems=check_thresholds(d,'FA')
    poss=check_thresholds(d,'FP')
    delta0=(d['odd_dep']-d['even_dep'])*1.e6
    assert abs(delta0-box(a)['delta'])<.01
    res={k:d[k]for k in ['N_transit','new_N_transit','N_gap_2.0','MES','new_MES','sig_dep','trap_sig_dep','transit_sig_dep','trap_sig_epo','transit_sig_epo']}
    res.update(FA=problems,FP=poss)
    res['alternate']=bool(((d['sig_dep']>3)&((d['trap_sig_dep']>3)|(d['transit_sig_dep']>3)))|
                          (d['transit_sig_epo']>10)|(d['trap_sig_epo']>10))
    return res
def experiment(num=384,seed=421671,deep=32):
    vs={k:build(k)for k in [30,97,107,108]}
    s3=sample(3,'hybrid','mask','outer',N)
    output=[]
    rng=np.random.default_rng(seed)
    t0=time.time()
    for z in range(-2,num):
        for kind in (['data'] if z==-2 else (['clean'] if z==-1 else ['white','target_noise','control'])):
            draw={k:create(rng,kind) for k,create in vs.items()}
            for mode in ['mask','local']:
                a=np.vstack([s3]+[sample(k,'hybrid',mode,'outer',N,override=d)for k,(d,_) in draw.items()])
                r={'kind':kind,'trial':z,'seed':seed,'mode':mode,'n':len(a),**box(a)}
                if mode=='mask' and z<deep:r.update(full(a))
                for k,(_,idx) in draw.items():r['id'+str(k)]=idx
                if kind=='data':
                    name='hybrid_'+mode+'_outer_6'
                    m=pd.read_csv(DST/(name+'.csv')).iloc[0]
                    assert abs(r['delta']-(m.odd_dep-m.even_dep)*1.e6)<.01
                    print(r,flush=True)
                output.append(r)
        if z in [0,3,10] or (z+1)%32==0 or z==num-1:
            pd.DataFrame(output).to_csv(DEST/f'leo_inj_{seed}.csv',index=False)
            print('done',z,time.time()-t0,flush=True)
def collect():
    a=pd.concat([pd.read_csv(p)for p in sorted(DEST.glob('leo_inj_*.csv'))],ignore_index=True)
    out=[]
    for mode in ['mask','local']:
        v=a[a['mode']==mode]
        target=v.loc[v.kind=='data','delta'].mean()
        for kind,s in v.groupby('kind'):
            y=s[s.FA.notna()]
            out.append(dict(mode=mode,kind=kind,n=len(s),median=s.delta.median(),sd=s.delta.std(),lo=s.delta.quantile(.16),hi=s.delta.quantile(.84),
                            abs_ge=(s.delta.abs()>=abs(target)).mean(),pos_ge=(s.delta>=target).mean(),
                            deep=len(y),FA=y.FA.mean(),FP=y.FP.mean(),oddflag=y.alternate.mean(),N_valid=y.new_N_transit.mean()))
    t=pd.DataFrame(out);t.to_csv(OUT/'leo_injections.csv',index=False)
    print(t.round(4).to_string(index=False))
if __name__=='__main__':
    if len(sys.argv)>1:experiment(*map(int,sys.argv[1:]))
    collect()

