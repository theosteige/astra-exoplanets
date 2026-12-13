"""Recompute the simultaneous three-transit posterior and optional new chains.

Example: python fit.py --all-likelihoods --seed 143010
The default is a quick replay of the saved parameter coordinates. The seed
option creates a complete fresh 72-walker chain and never alters input files.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import argparse,tempfile,time
import model as f
from audit import require
import numpy as np,pandas as pd
ROOT=f.A.parent
KEYS=['period0','epoch0','k0','b0','depth0','hours0','ingress0','au0','radius0','period1','period2']
def posterior(h):
    with np.load(f.A/'joint.npz',allow_pickle=False)as data:
        require(h.names==data['names'].tolist(),'coordinate order')
        coords=data['coord'];s=data['seed'];lp=data['lp']
    require(len(coords)==62208 and len(np.unique(s))==4,'chain size')
    a=f.summary_draws(h,coords)
    a['seed']=s
    return coords,a,lp
def replay(h,full=False):
    params,z,lp=posterior(h)
    ref=pd.read_csv(ROOT/'checks/summary.csv')
    ref=ref[ref.tag=='rotation'].set_index('name')
    for k in KEYS:
        v=z[k].to_numpy()
        vals=f.values(v)
        stat=f.rhat(v.reshape(8,-1))
        want=ref.loc[k,['mid','lower','upper','q025','q975','Rhat']].to_numpy(dtype=float)
        require(np.allclose(vals+[stat],want,rtol=1.e-6,atol=1.e-9),'posterior mismatch '+k)
        if k in ['period0','epoch0','hours0','radius0']:
            print(f"{k:9s}   {vals[0]:.8g} (-{vals[1]:.5g}, +{vals[2]:.5g})  R-hat={stat:.5f}")
    # Compare the restricted quadratic form to the full time series.
    for p in params[::7709]:h.check(p)
    ix=np.arange(len(lp))if full else np.arange(0,len(lp),241)
    result=np.array([h.logp(params[i])for i in ix])
    worst=np.max(abs(result-lp[ix]))
    print(f"Evaluated {len(ix):,} posterior log densities from the light curves. Max |Δ| = {worst:.3g}")
    require(worst<.005,'joint posterior density mismatch')
    return z

def phase_test():
    # Compute control templates in each individual sector before summing
    # the fixed-model normal equations. No negative or weak controls removed.
    q=pd.read_csv(ROOT/'checks/scores_rot_free_6_4096.csv')
    m=f.body(0)
    for source in ['pdc','sap']:
        data=pd.concat([f.phases(f.normalize(s,source),4096)for s in f.SALL],ignore_index=True)
        import subsets
        subsets.check(source,data,m.days)
        for label,sectors in [('all',f.SALL),('train',f.SECS),('earlier',[13]),('omit94',[13,27,67,92])]:
            z=f.combine(data[data.s.isin(sectors)])
            hit=z[z.phase==0.].iloc[0]
            half=z[z.phase==-.5].iloc[0]
            c=z[(abs(z.days)>1.5*m.days)&(z.den>.5*hit.den)]
            r=q[(q.src==source)&(q.tag==label)&(q.col=='num')&(q.sign==1)].iloc[0]
            for x,y in [(r.z,hit.z),(r.depth,hit.depth),(r.err,hit.se),(r.anti_d,half.depth),
                        (r.maximum,c.z.max()),(r.minval,c.z.min()),(r.n,len(c))]:
                require(np.isclose(x,y,rtol=1.e-6,atol=1.e-6),'phase controls mismatch')
            print(f"{source} {label:7s}  {hit.depth:7.1f} ± {hit.se:.1f} ppm  local score {hit.z:5.2f}   largest control {c.z.max():.2f}")

def sample(h,seed):
    import emcee
    cfg=f.json.loads((f.A/'noise'/'rotation_143010.json').read_text())
    rng=np.random.default_rng(seed);np.random.seed(seed)
    x=h.init(cfg['walkers'],rng);h.check(x[0])
    model=emcee.EnsembleSampler(len(x),h.ndim,h.logp,moves=[(emcee.moves.StretchMove(a=2.),.58),(emcee.moves.DEMove(),.42)])
    start=time.monotonic()
    for i,step in enumerate(model.sample(x,iterations=cfg['steps'],progress=False),1):
        if i%800==0:print('Seed',seed,'step',i,'elapsed',round(time.monotonic()-start,1),flush=True)
    mat=model.get_chain(discard=cfg['burn'],thin=cfg['thin'],flat=True)
    z=f.summary_draws(h,mat)
    original,ref,lp=posterior(h)
    sel=ref.seed.to_numpy()==seed
    if sel.any():print('Same-seed coordinate agreement',np.array_equal(mat,original[sel]))
    # A different BLAS or math library can produce a different stochastic
    # trajectory. Report offsets relative to the pooled marginal SD.
    for k in KEYS:
        offset=(z[k].median()-ref[k].median())/ref[k].std()
        print(f'{k:10s}  {z[k].median():.10g}  shift {offset:+.3f} SD')
        require(abs(offset)<1.,'investigate posterior change in '+k)
    print('Fresh ensemble median checks passed.')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--seed',type=int,action='append',help='add a fresh full run, repeatable')
    p.add_argument('--all-likelihoods',action='store_true',help='check every retained log density')
    p.add_argument('--phase-test',action='store_true',help='regenerate all 4096 phase trials')
    p.add_argument('--new-noise',action='store_true',help='refit nuisance terms before fresh chains, requires --seed')
    args=p.parse_args()
    if args.new_noise and not args.seed:p.error('--new-noise requires at least one --seed')
    with tempfile.TemporaryDirectory()as d:
        f.setup(d,args.new_noise)
        h=f.Fold()
        if not args.new_noise:replay(h,args.all_likelihoods)
        if args.phase_test and not args.new_noise:phase_test()
        for seed in args.seed or []:sample(h,seed)
if __name__=='__main__':main()
