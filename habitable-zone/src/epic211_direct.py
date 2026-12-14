"""Direct calc_probs runs with measured UKIRT curve and external binary draws.

All 15 scenarios stay active. Record input digests and pool log evidences.
Each independent seed has a separately randomized low-discrepancy draw from
the same orbit catalogue. The model's pericenter cut is left in place.
"""
import sys,time,copy,tempfile
from epic211_molusc_input import HERE,PATHK
from epic211_joint import *
from epic211_odds import pooled,SC
def prepare():
    # Export in the environment with pyarrow. Sort by eligibility for the
    # native period cut then mass ratio for balanced sampling at small N.
    import epic211_sky_rates as r
    t,flags,tests=r.imaged('normal')
    live=t.a*(1.-t.e)>10.
    tab=pd.DataFrame(dict(i=t.i,a=t.a,e=t.e,q=t.q,cut=live))
    w=prior(t,close='all')*qpdf(t.q.to_numpy())/len(t)
    for tag,mode,sed in [('joint','strict','conservative'),('nosed','strict','off'),
                         ('stress','half','conservative'),('loss','imaging01','conservative')]:
        tab[tag]=w*tests[mode]*r.likelihood(t.q.to_numpy(),sed)
    tab=tab[(tab[['joint','nosed','stress','loss']]>0).any(axis=1)].sort_values(['cut','q'])
    out=HERE/'orbits.csv.gz'
    HERE.mkdir(exist_ok=True,parents=True)
    import gzip
    a=gzip.compress(tab.to_csv(index=False,float_format='%.14g').encode(),mtime=0)
    if out.exists():
        assert gzip.decompress(out.read_bytes())==gzip.decompress(a)
    else:out.write_bytes(a)
    print(len(tab),sha(out),sha(PATHK))
def draw(t,tag,n,seed,where):
    rng=np.random.default_rng(492900+seed)
    # Systematic resampling of the unnormalized binary contribution. The
    # missing portion [F,1) gives single stars, represented by zero padding.
    c=t[tag].cumsum().to_numpy()
    z=(np.arange(int(np.ceil(c[-1]*n)))+rng.random())/n
    indices=np.searchsorted(c,z[z<c[-1]],side='right')
    t=t.iloc[rng.permutation(indices)]
    a=pd.DataFrame({'semi-major axis(AU)':t.a,'eccentricity':t.e,'mass ratio':t.q,'orbit':t.i})
    a.to_csv(where,index=False,float_format='%.14g')
    return dict(n_selected=len(a),n_effective=int(t.cut.sum()),sha256=sha(where))
def main(tag,variant,n,start=6401,N=200000,curve='ukirt'):
    from epic211_marginals import setup_variant
    p=HERE/'orbits.csv.gz'
    t=pd.read_csv(p)
    assert np.all((t.a*(1.-t.e)>10.)==t.cut)
    assert curve in ('ukirt','none')
    star,args=setup_variant(variant)
    args.update(contrast_curve_file=str(PATHK)if curve=='ukirt'else None,filt='K'if curve=='ukirt'else 'Vis')
    dest=HERE/f'raw_{tag}_{variant}_{curve}_{start}_{N}.csv'
    rows=pd.read_csv(dest).to_dict('records')if dest.exists()else []
    assert [r['seed']for r in rows]==list(range(start,start+len(rows)))
    now=time.monotonic()
    with tempfile.TemporaryDirectory(prefix='triceratops-')as tmp:
        where=Path(tmp)/'binary.csv'
        args.update(molusc_file=str(where))
        for seed in range(start,start+n):
            h=draw(t,tag,N,seed,where)
            if seed-start<len(rows):
                assert rows[seed-start]['sha256']==h['sha256']
                continue
            target=copy.deepcopy(star)
            np.random.seed(seed)
            target.calc_probs(N=N,**args)
            assert not getattr(target,'FPP_degenerate',False)
            z={r.scenario:float(v)for r,v in zip(target.probs.itertuples(index=False),target.lnZ)}
            assert set(z)==set(SC)and np.isfinite(z['TP'])and not np.isnan(list(z.values())).any()
            rows.append(dict(seed=seed,N=N,**h,curve_sha=sha(PATHK)if curve=='ukirt'else 'absent',
                      orbit_table=sha(p),FPP=target.FPP,NFPP=target.NFPP,**z))
            a=pd.DataFrame(rows);temp=dest.with_suffix('.tmp')
            a.to_csv(temp,index=False)
            temp.replace(dest)
            if len(a)>=2:
                res=pooled(a,True)
                print(tag,variant,curve,len(a),round(time.monotonic()-now,2),
                      round(res['FPP'],6),round(res['jk_se'],6),round(res['STP'],6),flush=True)
def summary():
    data=[]
    for d in sorted(HERE.glob('raw_*.csv')):
        a=pd.read_csv(d)
        if len(a)<2:continue
        assert a.seed.is_unique and a.orbit_table.eq(sha(HERE/'orbits.csv.gz')).all()
        data.append(dict(file=d.name,mean_effective=a.n_effective.mean(),**pooled(a,True)))
    pd.DataFrame(data).to_csv(HERE/'summary.csv',index=False,float_format='%.13g')
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    elif sys.argv[1]=='summary':summary()
    else:
        for label in sys.argv[1].split(','):
            for v in sys.argv[2].split(','):
                main(label,v,*[int(x)for x in sys.argv[3:6]],*sys.argv[6:7])
