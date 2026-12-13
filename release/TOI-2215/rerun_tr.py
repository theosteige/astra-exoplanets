"""Fresh, optional TRICERATOPS 1.1.0 replay. Use the separate tr environment.

Read the post-calc_depths star table including flux ratios and tdepth. This
replays calc_probs without issuing a new remote TIC or synthetic field query.
See src/tic425_stress.py and src/tic425_coretr.py in the parent repository
for the archive, WCS propagation and aperture stage.
"""
from pathlib import Path
import os
for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[name]="1"
import argparse,json,time,importlib.metadata as metadata
import numpy as np,pandas as pd
from audit import HERE,require,vector
V=HERE/'validation'
PRIMARY="core_gaiaNom_tic_soar_1_9_1500000_8_253099"

def rerun(key,seed):
    import triceratops.triceratops as tr
    require(metadata.version('triceratops')=='1.1.0','expected triceratops 1.1.0')
    choices=pd.read_csv(V/'cases.csv')
    require(key in set(choices.config),"unknown config, see validation/cases.csv")
    x=choices.set_index("config").loc[key]
    results=pd.read_csv(V/'integrations.csv')
    results=results[results.config==key]
    if seed is None:seed=int(results.seed.min())
    require(seed in set(results.seed),"seed has no reference integration")
    r=results.set_index('seed').loc[seed]
    info=json.loads((V/('fit_'+x.phot+'.json')).read_text())
    a=pd.read_csv(V/('fold_'+x.phot+'.csv'))
    m=tr.target.__new__(tr.target)
    m.ID=425561347
    m.mission='TESS';m.sectors=np.asarray(info['sectors'])
    m.search_radius=10;m.N_pix=22
    m.background_population_source="gaia"
    m.trilegal_fname=str(V/"425561347_gaia_background.csv");m.trilegal_url=None
    m.stars=pd.read_csv(V/x.stars,dtype={'ID':str},float_precision='round_trip')
    require(m.stars.ID.iloc[0]=='425561347' and m.stars.tdepth.iloc[0]>0,'field star order')
    files=None if x.curve=='none' else [str(V/(x.curve+'.csv'))]
    print(f"Running {key} with seed {seed}",flush=True)
    start=time.monotonic()
    np.random.seed(seed)
    m.calc_probs(time=a.t.to_numpy(dtype=float),flux_0=a.flux.to_numpy(dtype=float),
        flux_err_0=info['use']*x.scale*1.e-6,P_orb=info['period'],contrast_curve_file=files,
        filt=['TESS'] if files else 'TESS',N=int(x.N),parallel=True,nsamples=int(x.ns),
        exptime=info['exptime'],verbose=0,dilution_corrected=True)
    require(not m.FPP_degenerate,'degenerate integration')
    q=m.probs.copy()
    q['lnZ']=m.lnZ;q['FPP']=m.FPP;q['NFPP']=m.NFPP
    row=vector(q)
    print(f"Wall time {time.monotonic()-start:.1f} s")
    for k in ['FPP','NFPP','STP']:
        print(f"{k}   recomputed {row[k]:.11g}   recorded {r[k]:.11g}")
        require(np.isclose(row[k],r[k],rtol=1.e-4,atol=1.e-11),"seeded replay differs on "+k)
    print('Seeded integration reproduced.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',default=PRIMARY)
    p.add_argument('--seed',type=int)
    arg=p.parse_args()
    rerun(arg.config,arg.seed)
