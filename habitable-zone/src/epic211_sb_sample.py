"""Re-evaluate the 26.67 d single-eclipse stress test and save a compact posterior.
Exposures, seeds and model are deliberately the same as in the timing study.
No secondary eclipse is required or vetoed. Each reduction is an alternative.
"""
from epic211_alternating import *
import gzip
def replay(group,seed,power=16,target=4096):
    b=Bank(group).stellar(M,R,3500.)
    b.setup()
    u=qmc.Sobol(4,scramble=True,seed=seed).random_base2(power)
    tables=[]
    for i in range(0,len(u),2048):
        s=build(b,u[i:i+2048],'singleall')
        key,l=next(synth(b,s,'singleall'))
        x=l+np.log(s['wt'])[:,None]
        x[~np.isfinite(x)]=-np.inf
        vals={k:s[k]for k in ('q','k','ci','a','e','w','f','b1','b2')}
        vals.update(sample=i+s['idx'],**{'lw_'+name:x[:,j]for j,name in enumerate(b.names)})
        tables.append(pd.DataFrame(vals))
    df=pd.concat(tables,ignore_index=True)
    ref=pd.read_csv(D/f'{group}_singleall_{power}_5728.csv')
    ref=ref[ref.seed==seed].set_index('case')
    rng=np.random.default_rng(6303253+seed)
    take=np.zeros(len(df),bool)
    for j,name in enumerate(b.names):
        z=df['lw_'+name].to_numpy()
        ln=logsumexp(z)
        assert abs(ln-power*np.log(2)-ref.loc[name,'lnZ'])<1.e-7
        q=np.exp(z-ln)
        assert np.isclose((q@q)**-1,ref.loc[name,'ess'],rtol=1e-7)
        # Scrambled equal-weight resampling selects the union of high probability
        # draws across similar apertures. Retain exact likelihood weights, not
        # resampling counts. Additional deterministic support to 1 - 1e-5.
        jj=np.argsort(-q)
        c=np.cumsum(q[jj])
        sub=jj[:1+np.searchsorted(c,1-1.e-5)]
        v=np.searchsorted(np.cumsum(q),(np.arange(target)+rng.random())/target)
        take[v]=True
        take[sub]=True
    out=df.loc[take].copy()
    out['seed']=seed
    for name in b.names:
        z=out['lw_'+name]
        assert np.exp(logsumexp(z)-ref.loc[name,'lnZ']-power*np.log(2))>1-1.00001e-5
    dest=Path('external_pixels/211904757/eb_joint')
    dest.mkdir(exist_ok=True,parents=True)
    f=dest/f'{group}_{seed}.csv.gz'
    out.to_csv(f,index=False,float_format='%.15g',compression=dict(method='gzip',mtime=0))
    print(group,seed,len(out),len(df),f.stat().st_size,flush=True)
if __name__=='__main__':
    for group in sys.argv[1].split(','):
        for seed in range(*map(int,sys.argv[2:4])):replay(group,seed)
