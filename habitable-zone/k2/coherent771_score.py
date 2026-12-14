"""Single-trial two-event recovery test with off-phase and inverse-sign controls."""
from coherent771_model import *
from heldout import predtest
PRODUCTS=('FCOR','SFF','PDC')
MODES=('line','step','quadratic','buffer')


def assess(t,y,resets,draws):
    assert len(t)>500 and np.all(np.diff(t)>0) and 3250.<t[0]<t[-1]<3350.
    assert np.isfinite(y).all()
    a,b,sigma,_=prep(t,y)
    out={label:predtest(a,b,sigma,draws[::8],sign)for label,sign in [('dip',1),('rise',-1)]}
    e,p,d=clock()
    for mode in MODES:
        k=np.ones(len(t),dtype=bool)
        if mode=='buffer'and len(resets):k&=cKDTree(resets[:,None]).query(t[:,None])[0]>1.15*CAD
        sig=scale(t[k],y[k])
        frames={}
        for j in TEST_CYCLES:
            f=fitwin(t[k],y[k],sig,e+j*p,d,j,16,mode,resets)
            if f:frames[j]=f
        v=absent(frames,draws)
        v.update(dict(n=int(k.sum()),noise=float(sig)))
        out[mode]=v
    return out


def quality(o,dref):
    eligible=[q for q in o['line']['events']if q['usable']]
    supported=[q for q in o['line']['events']if q['n']>=2 and q['support']>=.4]
    v=o['dip'];w=o['rise']
    positive=bool(v['corrected']>max(0.,w['corrected']) and v['measured_depth'] is not None)
    ratio=float(v['measured_depth']/dref)if v['measured_depth'] is not None else None
    primary=secondary=False
    if len(supported)==2 and positive:
        a,b=supported
        diff=abs(a['depth']-b['depth'])/np.hypot(a['err'],b['err'])
        zmin=min(a['z'],b['z'])
        secondary=bool(v['corrected']>=2.50 and v['phase_rank']<=.025 and .20<ratio<2.0 and zmin>.35)
        stress=(o['step']['ln_dip']>0 and o['quadratic']['ln_dip']>0)
        primary=bool(secondary and len(eligible)==2 and v['corrected']>=4.0 and v['phase_rank']<=.0025
                     and .35<ratio<1.80 and zmin>=1.50 and diff<=2.5 and o['line']['ln_dip']>=2.
                     and stress)
    return dict(covered=len(supported),sensitive=len(eligible),positive=positive,ratio=ratio,
                primary=primary,secondary=secondary)


def assess_all(groups,draws):
    assert set(groups)==set(PRODUCTS)
    results={name:assess(*groups[name],draws)for name in PRODUCTS}
    depth=float(np.median(draws[:,4]))
    tests={k:quality(v,depth)for k,v in results.items()}
    f,s,p=[tests[k]for k in PRODUCTS]
    if f['sensitive']<2 or min(s['covered'],p['covered'])<2:
        outcome='coverage'
    elif f['primary']and s['positive']and p['positive']and (s['secondary']or p['secondary']):
        outcome='recovery'
    else:
        outcome='miss'
    return dict(outcome=outcome,assessments=tests,scores=results)


def injection():
    # C5 timestamps translated into a mock observing window. No C16 data.
    f,_=data(5)
    a=f.time.to_numpy()
    e,p,d=clock()
    orig=abs(phase(a,p*.5,e))>.19
    post=read()
    t0,P,D,r,h=np.median(post,axis=0)
    gaps=a[(f.q.to_numpy()&(32768|524288|1048576))!=0]
    gaps=np.r_[gaps,.5*(a[:-1]+a[1:])[np.diff(a)>.03065]]
    rows=[]
    for offset in np.linspace(-7.2,7.2,13):
        shift=t0+np.mean(TEST_CYCLES)*P+offset-.5*(a.min()+a.max())
        t=a+shift
        profile=h*shape(phase(t,P,t0),D,r)
        for sign in (0,1,-1):
            groups={}
            for label in PRODUCTS:
                y=f[label].to_numpy()
                k=f.keep.to_numpy()&orig&np.isfinite(y)
                groups[label]=(t[k],y[k]-sign*profile[k],gaps+shift)
            res=assess_all(groups,post)
            for label,v in res['scores'].items():
                row=dict(offset=offset,sign=sign,source=label,outcome=res['outcome'],
                         z=v['dip']['corrected'],rank=v['dip']['phase_rank'],anti=v['rise']['corrected'],
                         predicted=v['dip']['predicted_z'],log_ratio=v['line']['ln_dip'],
                         **res['assessments'][label])
                rows.append(row)
    q=pd.DataFrame(rows)
    tests=q.query("source=='FCOR'").pivot(index='offset',columns='sign',values='z')
    assert (tests[1]>tests[-1]).all()
    save('injections',q)
    print(pd.crosstab(q.sign[q.source=='FCOR'],q.outcome).to_string())
    print(q.query("source=='FCOR' and sign==1")[['offset','outcome','z','rank','predicted']].round(4).to_string(index=False))


if __name__=='__main__':
    verify()
    injection()
