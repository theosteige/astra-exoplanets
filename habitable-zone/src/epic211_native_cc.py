"""Independent multi-filter calc_probs cross-check, preserving all scenarios.

The historical CFHT limit is rendered as a lower step, with explicit filter
color margins. The step is for the area of field sources. It is not used for
comoving orbits as calc_probs receives a separate external binary population.
"""
from pathlib import Path
import sys,copy,tempfile,json
import numpy as np,pandas as pd
from epic211_direct import HERE,PATHK,draw,SC,pooled,sha
from epic211_joint import bound_cfht,limit
D=HERE.parent/'multifilter'
def curve(key):
    y=bound_cfht()[0]
    margin={'nominal':.5,'weak':1.5,'zero':0.}[key]
    # Invert the discrete empirical limit. No inward or outer extrapolation.
    # Add a small positive color bias at each step boundary and go immediately
    # to the next larger radius. Beyond the last depth use the full field radius.
    x=np.arange(0,12.00005,.005)
    rr=1000*y.index.to_numpy()
    k=np.searchsorted(y.to_numpy(),x+margin+.005,side='left')
    radius=np.r_[rr,15000.][k]
    assert (np.diff(radius)>=0.).all()
    fine=np.linspace(0,11.99999,200001)
    true=np.r_[rr,15000.][np.searchsorted(y.to_numpy(),fine+margin,side='left')]
    assert np.all(np.interp(fine,x,radius)+1.e-8>=true)
    # Retain both sides of steps for linear interpolation by the package.
    cut=np.r_[True,np.diff(radius)!=0]|np.r_[np.diff(radius)!=0,True]
    f=D/f'cfht_{key}.csv'
    data=''.join(f'{a/1000:.7f},{b:.7f}\n' for a,b in zip(radius[cut],x[cut]))
    if not f.exists():f.write_text(data)
    assert f.read_text()==data
    return f
def run(key,case,n,tag='joint',N=200000):
    import epic211_marginals as m,epic211_horne as h
    D.mkdir(exist_ok=True,parents=True)
    if case.split('-')[0] in ('pos','sap8','horne'):
        star,args=h.setup(case);start=8360
    else:
        star,args=m.setup_variant(case);start=6401
    ref=HERE/f'raw_joint_{case}_ukirt_{start}_{N}.csv'
    if ref.is_file():ref=pd.read_csv(ref).set_index('seed')
    else:ref=None
    p=HERE/'orbits.csv.gz'
    tab=pd.read_csv(p);cf=curve(key)
    args.update(contrast_curve_file=[str(PATHK),str(cf)],filt=['K','Vis'])
    dest=D/f'raw_{tag}_{case}_{key}_{start}_{N}.csv'
    rec=pd.read_csv(dest).to_dict('records')if dest.exists()else []
    assert [r['seed']for r in rec]==list(range(start,start+len(rec)))
    csha=sha(cf);ksha=sha(PATHK);psha=sha(p)
    with tempfile.TemporaryDirectory(prefix='tricck')as tmp:
        fname=Path(tmp)/'orbits.csv'
        args.update(molusc_file=str(fname))
        for seed in range(start,start+n):
            row=dict(seed=seed,N=N,**draw(tab,tag,N,seed,fname),cfht=csha,ukirt=ksha,pop=psha)
            if seed-start<len(rec):
                for k,v in row.items():assert rec[seed-start][k]==v,k
                continue
            if ref is not None and seed in ref.index and tag=='joint':assert row['sha256']==ref.loc[seed,'sha256']
            target=copy.deepcopy(star)
            np.random.seed(seed)
            target.calc_probs(N=N,**args)
            assert not getattr(target,'FPP_degenerate',False)
            z={r.scenario:float(v) for r,v in zip(target.probs.itertuples(index=False),target.lnZ)}
            assert set(z)==set(SC)and np.isfinite(z['TP'])and not np.isnan(list(z.values())).any()
            if tag=='joint' and ref is not None and seed in ref.index:
                # Exact common random numbers. Only unrelated-field terms can change.
                same=['TP','EB','EBx2P','PTP','STP','PEB','PEBx2P','SEB','SEBx2P']
                np.testing.assert_allclose([z[k]for k in same],ref.loc[seed,same].astype(float).to_numpy(),rtol=0,atol=1e-7)
                for k in set(SC)-set(same):
                    assert z[k]<=ref.loc[seed,k]+1.e-6,(seed,k,z[k],ref.loc[seed,k])
            rec.append(dict(**row,FPP=target.FPP,NFPP=target.NFPP,**z))
            tmpdest=dest.with_suffix('.tmp');pd.DataFrame(rec).to_csv(tmpdest,index=False);tmpdest.replace(dest)
            if len(rec)>=2 and (len(rec)%5==0 or len(rec)==n):
                v=pooled(pd.DataFrame(rec),True)
                print(key,case,tag,len(rec),*[round(v[k],7)for k in ['FPP','jk_se','EB_primary','background']],flush=True)
def report():
    rows=[]
    for f in sorted(D.glob('raw_*.csv')):
        x=pd.read_csv(f)
        if len(x)<2:continue
        t,case,key,st,N=f.stem.split('_')[1:]
        assert (x.cfht==sha(curve(key))).all()and(x.ukirt==sha(PATHK)).all()
        assert (x['pop']==sha(HERE/'orbits.csv.gz')).all()
        rows.append(dict(tag=t,case=case,key=key,file=f.name,**pooled(x,True)))
    pd.DataFrame(rows).to_csv(D/'summary.csv',index=False,float_format='%.13g')
if __name__=='__main__':
    if sys.argv[1]=='report':report()
    else:
        for k in sys.argv[1].split(','):
            for v in sys.argv[2].split(','):
                run(k,v,int(sys.argv[3]),sys.argv[4]if len(sys.argv)>4 else 'joint')
