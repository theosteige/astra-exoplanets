"""Independent static composite likelihood sensitivity of TRICERATOPS hypotheses.

No astrometric likelihood repeated. Use conditional-on-distance spectra and
photometry once. A documented LR is not a binary occurrence prior. Explicitly
compare excluding and retaining all EB weights. No update from radial velocities,
timing, rotational age, multiplicity flags or repeated variants in this module.
"""
from epic211_odds import *
from scipy.special import expit
SED=TOP/'sed211/results'
ST=V/'composite'
Q=(np.arange(SIZE)+.5)/SIZE
def curves():
    a=pd.read_csv(SED/'lr_vs_q_all_variants.csv').pivot(index='q',columns='variant',values='lr')
    assert np.allclose(a.loc[0],1) and not a.isna().any().any()
    def curve(v):
        return np.interp(np.maximum(.28,Q),a.index,v)
    cons=curve(a.conservative)
    return dict(conservative=cons,nominal=curve(a.nominal),maximum=curve(a.max(axis=1)),
                sqrt=np.sqrt(cons),nir=curve(a.spec_plus_NIR_only),floor=np.maximum(cons,.1),off=np.ones(SIZE))
def weight(t,g):
    def chosen(label='strict',miss=0.,close='suppressed',model='physical',ecc='uniform',**kw):
        return rate(t,g[label],how=model,close=close,ecc=ecc,targeted=miss,**kw)[0]
    r={'strict':chosen(),'joint':chosen('joint'),'old':chosen('old-psf'),
       'stable':chosen(close='stable'),'wide':chosen(close='molusc'),'beta':chosen(ecc='beta'),
       'thermal':chosen(ecc='thermal'),'package':chosen(model='package'),'weaker':chosen('half-response'),
       'faint':chosen('coarse'),'all':chosen(close='all'),'imaging01':chosen(miss=.01),
       'imaging02':chosen(miss=.02),'imaging05':chosen(miss=.05),
       'imaging08':chosen(miss=2./26.),'imaging12':chosen(miss=3./26.),'imaging20':chosen(miss=.20)}
    z=t.a.to_numpy()
    suppress=np.interp(np.log10(z),[0.,1.,np.log10(200.)],[0.,.15,1.])
    r['smooth']=qrate(t,prior(t,close='all')*mask(g['strict'])*suppress)
    for a0 in (10,20):
        sig=1.16
        w=.268/(sig*np.sqrt(2*np.pi))*np.exp(-.5*((np.log10(z)-np.log10(a0))/sig)**2)*np.log10(4500/.15)
        r['winters'+str(a0)]=qrate(t,w*mask(g['strict'])*suppress)
    return r
def apply(d,grid,lr,rates,case,model='strict',sed='conservative',eb='full',bg=1.,stp=1.,ptp=True):
    # The nuisance ratio for a twin follows the faintest possible penalty
    # in 0.95<=q<=1. The ordinary one-period EB is retained in full.
    v=d.copy();x=lr[sed]
    w=rates[model]*x
    v['STP']=sc_grid(grid['STP'],w)+np.log(stp)
    v['PTP']=sc_grid(grid['PTP'],w) if ptp else -np.inf
    if eb!='none':v['EBx2P']+=np.log(np.max(x[Q>=.95]))
    for k in BEBS:
        if eb=='full':
            # No spectral constraint on triples. Retain all allowed short periods.
            v[k]=sc_grid(grid[k],rates['all'])
        elif eb=='ceiling' or eb=='none':v[k]=d['none_'+k]
        elif eb=='wide':v[k]=sc_grid(grid[k],rates[model])
        else:raise ValueError(eb)
    v[BEB]=d[BEB]+np.log(bg)
    pp=pooled(v)
    return dict(case=case,pop=model,sed=sed,eb=eb,bg=bg,STP_scale=stp,ptp=ptp,**pp)
def run():
    ST.mkdir(exist_ok=True,parents=True)
    t=pd.concat([read(*s)for s in SEEDS],ignore_index=True)
    g=diagnostics(t)
    r=weight(t,g)
    y=curves()
    pd.DataFrame(dict(q=Q,**r,**{'lr_'+k:v for k,v in y.items()})).to_csv(ST/'rates.csv',index=False)
    rows=[]
    tests={k:dict(model=k)for k in r}
    tests.update({'sed_'+k:dict(sed=k)for k in y})
    tests.update(no_triple_credit=dict(eb='ceiling'),no_eb_credit=dict(eb='none'),
        wide_triple=dict(eb='wide'),background_pi=dict(bg=np.pi,ptp=False),
        miss02_pi=dict(model='imaging02',bg=np.pi),miss05_pi=dict(model='imaging05',bg=np.pi),
        miss08_pi=dict(model='imaging08',bg=np.pi),miss12_pi=dict(model='imaging12',bg=np.pi),
        robust=dict(model='imaging02',bg=np.pi,stp=1.5,ptp=False),
        kp=dict(stp=2.),kp_pi=dict(stp=2.,bg=np.pi),potential=dict(model='stable',sed='maximum',eb='ceiling',bg=np.pi,stp=2.,ptp=False),
        stacked=dict(model='imaging05',sed='sqrt',eb='ceiling',bg=np.pi,stp=2.,ptp=False))
    for path in sorted((V/'conditional').glob('*_200000_2001.npz')):
        d=pd.read_csv(path.with_suffix('.csv'));case=d.case.iloc[0]
        with np.load(path)as f:grid=dict(f)
        assert np.array_equal(grid['seed'],d.seed)
        for lab,p in tests.items():
            rows.append(dict(label=lab,**apply(d,grid,y,r,case,**p)))
    a=pd.DataFrame(rows)
    a.to_csv(ST/'cases.csv',index=False,float_format='%.12g')
    cols=['strict','background_pi','sed_maximum','no_triple_credit','imaging05','imaging08','robust','potential','stacked']
    s=a.pivot(index='case',columns='label',values='FPP')[cols]
    s.to_csv(ST/'overview.csv')
    print((100*s).round(3).to_string())
    q=a[a.label.eq('strict')].set_index('case')
    print((100*q[['FPP','jk_se','EB_primary','EB_bound','STP','BTP','BEB','BEBx2P']]).round(4).to_string())
if __name__=='__main__':run()
