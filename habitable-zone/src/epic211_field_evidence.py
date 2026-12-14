"""Extract actual posterior weight versus contaminating-star contrast.

This diagnostic uses the original background Monte Carlo draw on the original
seed. Keep the native probabilities unchanged and calculate the likelihood
per square arcsecond, for subsequent empirical position integration.
"""
from epic211_marginals import *
ROOT=OUT/'field'
CACHE=Path('external_pixels/211904757/field')
KEYS=('DTP','DEB','DEBx2P','BTP','BEB','BEBx2P')
def run_one(name,seed,star,args,N):
    path=CACHE/f'{name}_{N}_{seed}.npz'
    if path.exists():return dict(np.load(path))
    native=ml._log_mean_exp
    trace={};values={};tails={}
    def observe(logw,*,N_total):
        result=native(logw,N_total=N_total)
        frame=sys._getframe(1)
        key=frame.f_code.co_name[4:]
        if key in KEYS:
            if key in trace:key+='x2P'
            assert key not in trace and key in KEYS
            l=frame.f_locals
            raw=l['lnL_twin' if key.endswith('x2P')else 'lnL']
            np.testing.assert_allclose(raw+l['lnprior_companion'],logw,rtol=0.,atol=0.,equal_nan=True)
            good=np.isfinite(logw)
            dm=-l['delta_mags_list'][0][good]
            assert np.all(dm>=0)
            area_density=l['N_comp']/.1/3600.**2
            lo=raw[good]+np.log(area_density)
            r,u=np.loadtxt(args['contrast_curve_file'],delimiter=',',unpack=True)
            pred=lo+2*np.log(np.interp(dm,u,r))
            np.testing.assert_allclose(pred,logw[good],rtol=1.e-10,atol=1.e-6)
            # Record the unconditioned background likelihood per square
            # arcsecond with 50-millimag bins. Last bin includes fainter sources.
            bins=np.clip(np.floor(dm*20).astype(int),0,239)
            tab=np.full(240,-np.inf)
            np.logaddexp.at(tab,bins,lo-np.log(N_total))
            trace[key]=tab;values[key]=result
            tails[key]=logsumexp(lo)-np.log(N_total)+2*np.log(2.2)
        return result
    t=copy.deepcopy(star)
    np.random.seed(seed)
    with patch.object(ml,'_log_mean_exp',observe):t.calc_probs(**args,N=N)
    z={r.scenario:float(v)for r,v in zip(t.probs.itertuples(index=False),t.lnZ)}
    assert sorted(trace)==sorted(KEYS) and len(z)==15
    for k,v in values.items():np.testing.assert_allclose(v,z[k],rtol=0.,atol=1.e-9)
    rec=dict(seed=seed,N=N,case=name,NFPP=t.NFPP,FPP=t.FPP,**z,**{'none_'+k:v for k,v in tails.items()})
    np.savez_compressed(path,record=json.dumps(rec),**trace)
    return dict(np.load(path))
def driver(name,n,start=2001,N=200000):
    ROOT.mkdir(exist_ok=True,parents=True);CACHE.mkdir(exist_ok=True,parents=True)
    s,args=setup_variant(name)
    t=time.time()
    rows=[];storage={k:[]for k in KEYS}
    ref=COND/f'{name}_{N}_{start}.csv'
    for seed in range(start,start+n):
        v=run_one(name,seed,s,args,N)
        row=json.loads(v['record'].item())
        if ref.exists():
            z=pd.read_csv(ref).set_index('seed')
            if seed in z.index:
                for k in ['TP','STP','EBx2P','FPP',*KEYS]:
                    np.testing.assert_allclose(z.loc[seed,k],row[k],rtol=0.,atol=1.e-8)
        if name=='primary' and 2001<=seed<=2015:
            old=pd.read_csv(OUT/'imaging_runs.csv').query("variant=='reference'").set_index('seed')
            for k in KEYS:
                np.testing.assert_allclose(row['none_'+k],old.loc[seed,f'{TIC_ID}:{k}'],rtol=0.,atol=1.e-6)
        rows.append(row)
        for k in KEYS:storage[k].append(v[k])
        print(name,seed,round(time.time()-t,1),row['FPP'],flush=True)
    dest=ROOT/f'{name}_{N}_{start}'
    np.savez_compressed(dest.with_suffix('.npz'),N=N,seed=np.arange(start,start+n),**storage)
    pd.DataFrame(rows).to_csv(dest.with_suffix('.csv'),index=False)
if __name__=='__main__':
    for i in sys.argv[1].split(','):driver(i,*map(int,sys.argv[2:]))

