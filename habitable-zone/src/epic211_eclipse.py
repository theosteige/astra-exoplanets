"""Reproduce native TP and EB draws and diagnose timing of equal-depth binaries.

Standalone identical-seed runs of mission=K2 lnZ_TTP and lnZ_TEB are
verified against every available complete calc_probs batch. Timing
diagnostics are post-processing only. No sample is removed from the
native estimates. The two angles test the sampler and PyTransit conventions.
"""
from epic211_marginals import setup_variant,ml,patch,np,pd,COND,OUT,logsumexp
from pathlib import Path
import sys,time
DEST=OUT/'twins'
def deltat(p,e,arg):
    def mean(f):
        E=2.*np.arctan2(np.sqrt(1.-e)*np.sin(f/2.),np.sqrt(1.+e)*np.cos(f/2.))
        return E-e*np.sin(E)
    w=np.radians(arg)
    return p*((mean(1.5*np.pi-w)-mean(.5*np.pi-w))%(2.*np.pi)/(2.*np.pi)-.5)
def collect(variant,seeds,N=200000):
    star,args=setup_variant(variant)
    k=star.stars.iloc[0]
    a=(args['time'],1.+(args['flux_0']-1.),args['flux_err_0'],args['P_orb'],k.mass,k.rad,k.Teff,
        0.,N,False,'K2',args['flatpriors'],args['exptime'],args['nsamples'])
    files=sorted(COND.glob(f'{variant}_{N}_2001.csv'))
    ref=pd.read_csv(files[0]).set_index('seed') if files else None
    DEST.mkdir(exist_ok=True,parents=True)
    temp=Path('external_pixels/211904757/twins')
    temp.mkdir(exist_ok=True,parents=True)
    begin=time.time()
    rows=[];draws=[]
    for seed in seeds:
        cache=temp/f'{variant}_{N}_{seed}.npz'
        if not cache.exists():
            np.random.seed(seed)
            tp=ml.lnZ_TTP(*a)
            function=ml._log_mean_exp
            record={}
            def trace(logw,*,N_total):
                frame=sys._getframe(1)
                l=frame.f_locals
                if frame.f_code.co_name=='lnZ_TEB' and logw is l['lnL_twin']:
                    keep=np.flatnonzero(np.isfinite(logw))
                    for j in ['qs','eccs','argps','masses','radii','fluxratios','b_twin','a_twin','incs','lnL_twin']:
                        record[j]=np.asarray(l[j])[keep]
                    record['idx']=keep
                return function(logw,N_total=N_total)
            with patch.object(ml,'_log_mean_exp',trace):e,b=ml.lnZ_TEB(*a)
            assert record
            np.savez_compressed(cache,TP=tp['lnZ'],EB=e['lnZ'],EBx2P=b['lnZ'],**record)
        with np.load(cache)as z:
            obs={k:float(z[k])for k in ['TP','EB','EBx2P']}
            data=pd.DataFrame({k:z[k]for k in z.files if k not in obs})
        if ref is not None and seed in ref.index:
            for col in obs:np.testing.assert_allclose(obs[col],ref.loc[seed,col],atol=1.e-7,rtol=0.)
        data['seed']=seed
        data['offset_prior']=deltat(2*a[3],data.eccs,data.argps)
        data['offset_model']=deltat(2*a[3],data.eccs,90.-data.argps)
        assert (data.qs>=.95).all()
        score=data.lnL_twin.to_numpy()
        timing={}
        for name in ('offset_prior','offset_model'):
            for limit in (10,30,60,120,240):
                ok=np.abs(data[name].to_numpy())*1440<=limit
                timing[f'{name}_{limit}']=float(logsumexp(score[ok])-np.log(N))
        np.testing.assert_allclose(logsumexp(score)-np.log(N),obs['EBx2P'],atol=1.e-8,rtol=0.)
        rows.append(dict(seed=seed,N=N,finite=len(score),**obs,**timing))
        # Retain the 50 most likely eclipsing geometries for each seed.
        draws.append(data.nlargest(50,'lnL_twin'))
        if seed%4==1:print(variant,seed,'elapsed',round(time.time()-begin,1),flush=True)
    out=pd.DataFrame(rows)
    out.to_csv(DEST/f'{variant}_eclipse.csv',index=False)
    pd.concat(draws,ignore_index=True).to_csv(DEST/f'{variant}_draws.csv.gz',index=False,
        compression={'method':'gzip','mtime':0},float_format='%.12g')
    print(variant,'EBx2P versus TP',np.exp(logsumexp(out.EBx2P)-logsumexp(out.TP)),
          'weighted near-equality fractions at 60 min',
          [float(np.exp(logsumexp(out[k])-logsumexp(out.EBx2P)))for k in ['offset_model_60','offset_prior_60']],flush=True)
if __name__=='__main__':
    for v in sys.argv[1].split(','):collect(v,range(2001,2001+int(sys.argv[2])))
