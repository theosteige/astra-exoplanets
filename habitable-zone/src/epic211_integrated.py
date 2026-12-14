"""Conditional and raw comparisons for EPIC 211904757.

Use only recorded terms or separate, explicitly labeled model extensions.
Pooled evidences rather than averages of seed-level probabilities. The
late-stage diagnostic replaces a conditional secondary-planet / target
ratio; raw native outputs are kept intact in a different table.
"""
from epic211_sky_rates import *
from epic211_odds import SC,GOOD,BEBS,pooled,sc_grid
Q=(np.arange(160)+.5)/160
def lmean(m,axis=0):
    return logsumexp(m,axis=axis)-np.log(m.shape[axis])
@lru_cache(None)
def rates(tag):
    x=pd.read_csv(W/f'{tag}_rates.csv')
    x['q']=(x.lo+x.hi)*.5/M
    return x
@lru_cache(None)
def read_grid(case,key,law,exp):
    p=F/f'evidence_{case}_{key}_{law}_{exp}.npz'
    with np.load(p)as f:d=dict(f)
    assert len(set(d['seed']))==len(d['seed'])and int(d['N'])==2**exp
    return d
@lru_cache(None)
def ratios(case,label,law='mam',power=16):
    target=read_grid(case,'target','native'if law=='native'else 'mam',16 if law!='native'else power)
    u=target[label][:,0,0]
    parts={}
    for k in ('normal','ultra'):
        if k=='ultra'and law=='native':continue
        val=read_grid(case,k,law,power)[label]
        mass=val[:,0,:]
        alpha=lmean(mass)-lmean(u)
        parts[k]=dict(weight=np.exp(alpha),raw=val,den=u,
                      ess=np.exp(2*logsumexp(mass,axis=0)-logsumexp(val[:,1,:],axis=0)))
    return parts
def companion(case,label,model='strict',sed='conservative',law='mam',power=16,sub=1.):
    info=ratios(case,label,law,power)
    rows=[]
    for k,z in info.items():
        d=rates(k);q=d.q.to_numpy()
        r=d[model].to_numpy()*likelihood(q,sed)*(sub if k=='ultra'else 1.)
        m=z['raw'][:,0,:];t=z['den']
        with np.errstate(divide='ignore'):
            u=logsumexp(m+np.log(r)[None,:],axis=1)
        val=z['weight']@r
        np.testing.assert_allclose(np.exp(lmean(u)-lmean(t)),val,rtol=1.e-11)
        # Small Sobol scramble standard error, conditional on the orbit grid.
        # Hold the denominator fixed for the numerator error and vice versa.
        s=np.exp(u-lmean(t))
        num_se=s.std(ddof=1)/np.sqrt(len(s))
        den_se=np.exp(t-lmean(t)).std(ddof=1)/np.sqrt(len(t))
        rows.append(dict(key=k,value=val,num_se=num_se,den_se=den_se,ess=np.sum(z['ess'])))
    a={i['key']:i['value'] for i in rows}
    total=sum(a.values())
    return dict(normal=a.get('normal',0.),ultra=a.get('ultra',0.),ratio=total,
              qmc_se=np.sqrt(sum(x['num_se']**2 for x in rows)+(total*rows[0]['den_se'])**2))
def vectors(model,sed):
    t=rates('normal')
    def interp(x):return np.interp(Q,t.q,x)
    # The native package has no companion below 0.10 Msun. Estimated
    # conditional f_comp only, without a second factor of p(q).
    return interp(t[model])*likelihood(Q,sed),interp(t['all'])
@lru_cache(None)
def grids(name):
    fi=f'{name}_200000_2001'
    loc=V/'field'/fi
    b=pd.read_csv(loc.with_suffix('.csv'))
    d=pd.read_csv((V/'conditional'/fi).with_suffix('.csv'))
    with np.load(loc.with_suffix('.npz'))as f:field=dict(f)
    with np.load((V/'conditional'/fi).with_suffix('.npz'))as f:q=dict(f)
    n=len(b)
    assert n<=len(d) and np.array_equal(d.seed.iloc[:n],b.seed) and np.array_equal(b.seed,field['seed'])
    assert np.array_equal(d.seed,q['seed'])
    d=d.iloc[:n].copy()
    np.testing.assert_allclose(d[SC].values,b[SC].values,atol=1.e-8,rtol=0.)
    area=pd.read_csv(V/'field/effective_area.csv')
    assert len(area)==240 and np.allclose(area.delta_T,(np.arange(240)+.5)/20.)
    return d,b,q,field,area
def evaluate(name,case,label,model='strict',sed='conservative',sky='main',eb='full',law='mam',power=16,
             sub=1.,boost=1.,composite=True,mode='physical',incptp=True,bg=1.):
    # Only field scenarios with the eclipsed source OFF target are
    # reweighted spatially using the difference image. Use a full circular
    # 2.2 arcsec prior area for diluted target branches, with pi restored.
    d,b,q,field,area=grids(name);n=len(d)
    v=d.copy()
    for k in ['BTP','BEB','BEBx2P']:
        v[k]=sc_grid(field[k],area[sky].to_numpy())+np.log(bg)
    for k in ['DTP','DEB','DEBx2P']:
        v[k]=b['none_'+k]+np.log(np.pi*bg)
    p,ebf=vectors(model,sed)
    v['PTP']=sc_grid(q['PTP'][:n],p)if incptp else -np.inf
    raw_stp=sc_grid(q['STP'][:n],p)
    old_ratio=np.exp(lmean(raw_stp)-lmean(v.TP.to_numpy()))
    x=companion(case,label,model,sed,law,power,sub)
    if mode=='physical':v['STP']=v.TP+np.log(x['ratio']*boost)
    elif mode=='native':v['STP']=raw_stp
    elif mode=='plus':
        v['STP']=np.logaddexp(raw_stp,v.TP+np.log(x['ultra']))+np.log(boost)
    else:raise ValueError(mode)
    if composite:
        v['EBx2P']+=np.log(np.max(likelihood(Q[Q>=.95],sed)))
    # With no credit against the unresolved triple, use the package
    # full 2.2 arcsec binary prior or the entire short-period-inclusive grid.
    for k in BEBS:
        v[k]=d['none_'+k] if eb=='ceiling' else sc_grid(q[k][:n],ebf)
    stats=pooled(v)
    return dict(pipeline=name,case=case,law=law,power=power,shape=label,orbits=model,
                sed=sed,sky=sky,mode=mode,prior_eb=eb,eb_sed=composite,ptp=incptp,
                subrate=sub,boost=boost,bg=bg,package_stp_odds=old_ratio,**x,**stats)
def mass_checks():
    rows=[];bins=[]
    keys=['primary','measured','pdc','sff','old75','weather','nosurge']
    for case in keys:
        for key in read_grid(case,'target','mam',16):
            if not key.startswith(('radius_','flat_')):continue
            for model in ['strict','pair','before','half','imaging01','imaging05','smooth','stable','winters10']:
                rec=companion(case,key,model)
                rows.append(dict(case=case,label=key,model=model,**rec))
            if key not in ('radius_base','flat_base'):continue
            for part,z in ratios(case,key).items():
                t=rates(part)
                v=z['weight']
                tab=pd.DataFrame(dict(case=case,label=key,key=part,lo=t.lo,hi=t.hi,q=t.q,LR=likelihood(t.q),ess=z['ess'],
                                     odds=v,strict=t.strict,with_sed=t.strict*likelihood(t.q)*v))
                bins.append(tab)
    pd.DataFrame(rows).to_csv(W/'companion_odds.csv',index=False,float_format='%.12g')
    pd.concat(bins).to_csv(W/'mass_bins.csv',index=False,float_format='%.12g')
def native():
    rows=[]
    for p in (V/'native').glob('result_*.csv'):
        h=pd.read_csv(p)
        if len(h)<2:continue
        rows.append(dict(file=p.name,**pooled(h,True)))
    pd.DataFrame(rows).sort_values('file').to_csv(W/'native.csv',index=False,float_format='%.12g')
def run():
    check()
    native()
    mass_checks()
    cases={'primary':('primary','radius_base'),'sff':('sff','radius_base'),'pdc':('pdc','radius_base'),
         'flat':('primary','flat_base'),'noise':('primary','radius_noise'),'mild':('primary','radius_mild'),
         'empirical':('primary','radius_base')}
    tests={'reference':{},'physical_plus':dict(mode='plus'),'package_q':dict(mode='native'),
        'triple_ceiling':dict(eb='ceiling'),'no_twin_sed':dict(composite=False),'no_eb_credit':dict(eb='ceiling',composite=False),
        'subhalf':dict(sub=.5),'sub2':dict(sub=2.),'boost':dict(boost=1.5),'noptp':dict(incptp=False),
        'bg2':dict(bg=2.),'mix':dict(model='imaging02',sed='sqrt',eb='ceiling',boost=1.5,incptp=False)}
    for k in ['nominal','maximum','sqrt','nir','floor','off']:tests['sed_'+k]=dict(sed=k)
    for k in rates('normal').columns[7:]:
        if k!='q':tests['orbit_'+k]=dict(model=k)
    for k in pd.read_csv(V/'field/effective_area.csv').columns[2:]:tests['field_'+k]=dict(sky=k)
    rows=[]
    for name,(case,label)in cases.items():
        if not (V/'field'/f'{name}_200000_2001.npz').exists():continue
        for title,kw in tests.items():
            rows.append(dict(test=title,**evaluate(name,case,label,**kw)))
        if case=='primary':
            for law in ('bh5','bh1','red','bright','faint','small','large'):
                rows.append(dict(test='physics_'+law,**evaluate(name,case,label,law=law,power=15)))
    tbl=pd.DataFrame(rows)
    tbl.to_csv(W/'scenarios.csv',index=False,float_format='%.12g')
    sub=tbl[tbl.test.eq('reference')].set_index('pipeline')
    print('Reference, percentage points for FPP and ratios times 100',flush=True)
    print((100*sub[['FPP','jk_se','qmc_se','normal','ultra','EB_primary','EB_bound','background','NFPP']]).round(4).to_string(),flush=True)
    p=tbl.pivot(index='test',columns='pipeline',values='FPP')
    p.to_csv(W/'overview.csv',float_format='%.12g')
    print((100*p.loc[['reference','package_q','orbit_half','orbit_before','orbit_sm05','orbit_imaging05','orbit_winters10','orbit_stable','sed_maximum','sed_off','field_restricted','no_eb_credit','mix']]).round(3).to_string())
if __name__=='__main__':run()
