"""Native TRICERATOPS survivor-file interface, with measured orbit masks.

The CSV is a weighted resample of the registered orbit experiment, not a
claim to have run the external MOLUSC sampler. TRICERATOPS discards binaries
with pericenter <=10 au here. Use separate mass-resolved calculations to
test that constraint, as well as independent background and stellar priors.
"""
import sys,time,copy
import epic211_joint as J
import pandas as pd,numpy as np
from scipy.special import logsumexp
from pathlib import Path
NOM=J.V/'native'
def sample(label='strict',N=200000):
    NOM.mkdir(exist_ok=True,parents=True)
    t=pd.concat([J.read(*s)for s in J.SEEDS],ignore_index=True)
    masks=J.diagnostics(t)
    # Keep shorter pericenter orbits in the input so the native filter is
    # fully exposed. Rate includes singles through the package zero padding.
    mode={'diluted':'strict','floor':'strict','low-e':'strict','high-e':'strict'}.get(label,label)
    g=masks[mode]
    w=J.prior(t,ecc={'low-e':'low','high-e':'thermal'}.get(label,'uniform'),close='all')
    w*=J.qpdf(t.q.to_numpy())*J.mask(g,miss=.01 if label=='floor'else 0.,targeted=.05 if label=='diluted' else 0.)
    n=int(round(w.mean()*N))
    assert 0<n<N
    # A systematic deterministic draw plus a fixed independent permutation.
    # Do not allow ordered draws to align with identical planet parameters.
    rng=np.random.default_rng(240014)
    ind=rng.permutation(len(w))
    c=np.cumsum(w[ind]); j=np.searchsorted(c,c[-1]*(np.arange(n)+.5)/n)
    sub=t.iloc[ind[j]].copy().sample(frac=1.,random_state=8113)
    out=pd.DataFrame({'semi-major axis(AU)':sub.a,'eccentricity':sub.e,'mass ratio':sub.q,
                      'orbit':sub.i,'scramble':sub.seed})
    path=NOM/f'survivors_{label}_{N}.csv'
    prior=J.sha(path)if path.exists()else None
    blob=out.to_csv(index=False,float_format='%.12g').encode()
    if prior:assert path.read_bytes()==blob
    else:path.write_bytes(blob)
    after=int((sub.a*(1.-sub.e)>10.).sum())
    assert after>0
    print(label,N,'raw survivors',n,'pericenter >10',after,'rate',after/N,flush=True)
    path.with_suffix('.sha256').write_text(J.sha(path)+'  '+path.name+'\n')
    return path
def run(label,variant,n,start=2001,N=200000):
    from epic211_marginals import setup_variant
    path=NOM/f'survivors_{label}_{N}.csv'
    if not path.exists():path=sample(label,N)
    receipt=path.with_suffix('.sha256')
    assert receipt.read_text().split()[0]==J.sha(path)
    star,args=setup_variant(variant)
    args['contrast_curve_file']=None
    args['molusc_file']=str(path)
    dest=NOM/f'result_{label}_{variant}_{start}_{N}.csv'
    rows=pd.read_csv(dest).to_dict('records')if dest.exists()else []
    assert all(r['sha256']==J.sha(path)for r in rows)
    assert [r['seed']for r in rows]==list(range(start,start+len(rows)))
    tick=time.time()
    for seed in range(start+len(rows),start+n):
        target=copy.deepcopy(star)
        np.random.seed(seed)
        target.calc_probs(N=N,**args)
        assert not getattr(target,'FPP_degenerate',False)
        z={r.scenario:float(v)for r,v in zip(target.probs.itertuples(index=False),target.lnZ)}
        assert len(z)==len(target.probs)==15 and np.isfinite(z['TP']) and not np.isnan(list(z.values())).any()
        assert target.NFPP<1.e-8
        rows.append(dict(seed=seed,N=N,sha256=J.sha(path),FPP=target.FPP,NFPP=target.NFPP,**z))
        pd.DataFrame(rows).to_csv(dest,index=False)
        print(label,variant,seed,round(time.time()-tick,1),round(target.FPP,7),f"STP {z['STP']:.4f}",flush=True)
    a=pd.DataFrame(rows).loc[:,'TP':'BEBx2P']
    e=logsumexp(a.values,axis=0)
    y=pd.Series(np.exp(e-logsumexp(e)),index=a.columns)
    print('POOLED',label,variant,1.-y[['TP','DTP','PTP']].sum(),y.STP,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='prepare':
        for mask in sys.argv[2].split(','):sample(mask)
        sys.exit()
    for label in sys.argv[1].split(','):
        for variant in sys.argv[2].split(','):
            run(label,variant,*map(int,sys.argv[3:]))
