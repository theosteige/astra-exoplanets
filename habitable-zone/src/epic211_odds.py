"""Pool independent batches in evidence space. Report assumptions explicitly.

The ordinary runs do not interface with this file. The conditional tests
are a separate sensitivity analysis of recorded TRICERATOPS integrands.
Each Monte Carlo batch uses the same sample count within a given report.
"""
from epic211_joint import *
SC=['TP','EB','EBx2P','PTP','PEB','PEBx2P','STP','SEB','SEBx2P','DTP','DEB','DEBx2P','BTP','BEB','BEBx2P']
GOOD=['TP','PTP','DTP']
BEB=['BTP','BEB','BEBx2P','DEB','DEBx2P']
BEBS=['PEB','PEBx2P','SEB','SEBx2P']
RVS=['EB','EBx2P']
BOUND=['STP','PTP']+BEBS
def pooled(d,check=False):
    z=d[SC].to_numpy(float)
    assert not np.isnan(z).any()
    assert d.N.nunique()==1 and d.NFPP.eq(0.).all() and d.seed.is_unique
    n=len(d)
    m=logsumexp(z,axis=0)
    probs=pd.Series(np.exp(m-logsumexp(m)),index=SC)
    fcols=np.array([k not in GOOD for k in SC])
    if check:
        individual=np.exp(logsumexp(z[:,fcols],axis=1)-logsumexp(z,axis=1))
        np.testing.assert_allclose(d.FPP,individual,rtol=0.,atol=2.e-11)
    # Jackknife in linear evidence space with stable scaling.
    a=np.exp(z-z.max())
    denom=a.sum(axis=1)
    num=a[:,fcols].sum(axis=1)
    loo=(num.sum()-num)/(denom.sum()-denom)
    val=probs.loc[[k for k in SC if k not in GOOD]].sum()
    assert abs(val-num.sum()/denom.sum())<1.e-10
    return dict(n=n,total=int(n*d.N.iloc[0]),FPP=val,jk_se=np.std(loo)*np.sqrt(n-1),
              jk_max=loo.max(),jk_min=loo.min(),NFPP=d.NFPP.max(),EB_primary=probs[RVS].sum(),
              EB_bound=probs[BEBS].sum(),background=probs[BEB].sum(),**probs.to_dict())
def sc_grid(m,rate):
    with np.errstate(divide='ignore'):
        return logsumexp(m+np.log(rate)[None,:],axis=1)
def models(t,g):
    opts={'central':('joint',{}),'high':('strict',{}),
        'primary-only':('nominal',{}),'original':('old-psf',{}),
        'weak-response':('half-response',{}),'coarse':('coarse',{}),
        'nomass':('strict',{'how':'package'}),'m1':('strict',{'how':'primary'}),
        'blend':('strict',{'how':'blend'}),'thermal':('strict',{'ecc':'thermal'}),
        'low-e':('strict',{'ecc':'low'}),'beta':('strict',{'ecc':'beta'}),
        'width-20':('strict',{'bins':20}),'width-80':('strict',{'bins':80}),'width-160':('strict',{'bins':160}),
        'wide-only':('strict',{'close':'molusc'}),
        'smooth':('strict',{'close':'smooth'}),'stable':('strict',{'close':'stable'}),
        'pericenter':('strict',{'close':'pericenter'}),'all-close':('strict',{'close':'all'}),
        'no-AF':('no-AF',{}),'no-CFHT':('no-CFHT',{}),'no-astro':('no-astrometry',{}),
        'floor005':('strict',dict(miss=.005)),'floor01':('strict',dict(miss=.01)),
        'floor02':('strict',dict(miss=.02)),'floor05':('strict',dict(miss=.05)),
        'imaging05':('strict',dict(targeted=.05)),'imaging10':('strict',dict(targeted=.1)),
        'imaging02':('strict',dict(targeted=.02)),'imaging01':('strict',dict(targeted=.01)),
        'outer01':('strict',dict(outer=.01))}
    return {k:rate(t,g[o],**params)for k,(o,params)in opts.items()}
def audit(case,d,grid,weights):
    d=d.copy()
    out=[dict(case=case,model='native_static',**pooled(d,True))]
    for code in ['primary','high','envelope','weak','none']:
        v=d.copy()
        for k in BOUND:v[k]=d[code+'_'+k]
        if code=='primary':np.testing.assert_allclose(v[SC],d[SC],rtol=0.,atol=1.e-7)
        out.append(dict(case=case,model='contour_'+code,**pooled(v)))
    assert np.array_equal(d.seed,grid['seed'])
    assert np.all(d.N==grid['N'])
    assert grid['STP'].shape==(len(d),SIZE)
    # Main conditional case keeps all background likelihoods from the main
    # static run. For the four bound EB branches, explicitly compare against
    # retaining *all* original no-imaging priors. No RV weights enter here.
    for key,(p,frac) in weights.items():
        for alt in ['same','noEBcredit']:
            v=d.copy()
            for k in BOUND:
                v[k]=d['none_'+k] if k in BEBS and alt=='noEBcredit'else sc_grid(grid[k],p)
            val=pooled(v)
            out.append(dict(case=case,model=key+'_'+alt,probability=frac,**val))
        if key in ('high','central','imaging02','floor01'):
            other=v.copy()
            other['PTP']=-np.inf
            other[BEB]=v[BEB]+np.log(np.pi)
            out.append(dict(case=case,model=key+'_pi_noPTP',probability=frac,**pooled(other)))
            other['STP']+=np.log(1.5)
            out.append(dict(case=case,model=key+'_pi_noPTP_inflated',probability=frac,**pooled(other)))
    return out
def run():
    t=pd.concat([read(*s)for s in SEEDS],ignore_index=True)
    D.mkdir(exist_ok=True,parents=True)
    g=diagnostics(t)
    rates=models(t,g)
    pd.DataFrame(dict(q=(np.arange(SIZE)+.5)/SIZE,**{k:v[0]for k,v in rates.items()})).to_csv(D/'q_rates.csv',index=False)
    rows=[]
    for a in sorted((V/'conditional').glob('*_200000_2001.npz')):
        d=pd.read_csv(a.with_suffix('.csv'))
        key=d['case'].iloc[0]
        with np.load(a)as z:rows+=audit(key,d,dict(z),rates)
    u=pd.DataFrame(rows)
    u.to_csv(D/'odds.csv',index=False,float_format='%.12g')
    sel=['native_static','contour_weak','central_same','high_same','high_noEBcredit','high_pi_noPTP','floor01_same','stable_same','imaging05_same']
    s=u[u.model.isin(sel)].pivot(index='case',columns='model',values='FPP')[sel]
    s.to_csv(D/'overview.csv')
    print((100*s).round(3).to_string())
    print('Primary, percent',flush=True)
    r=u[u.case.eq('primary')&u.model.str.endswith('_same')]
    print((100*r.set_index('model')[['FPP','jk_se','STP','EB_primary','EB_bound','background']]).round(4).to_string())
if __name__=='__main__':run()
