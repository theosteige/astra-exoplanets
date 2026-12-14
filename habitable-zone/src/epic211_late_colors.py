"""Empirically anchored coeval low-mass secondary properties, shared by two environments."""
import numpy as np, pandas as pd, hashlib
from pathlib import Path
from functools import lru_cache
TOP=Path(__file__).resolve().parents[1]
SOURCE=TOP/'ultra211/results/ucd_contrasts_mass_age.csv'
LR=SOURCE.parent/'lr_low_q_weakest_extension.csv'
BUCKET=np.array([.5,1.,2.,3.,4.,6.,8.,12.,16.,20.])
MASS=np.linspace(.06,.10,41)
LAWS={f'a{a}':(a,'nom') for a in [1,2,3,5,8,10]}
LAWS.update(young=(.5,'nom'),bright=(5,'adv_bright'),faint=(5,'adv_faint'),
            hot=(1,'adv_bright'),cold=(8,'adv_faint'))
INP=TOP/'ultra211/provenance.json'
@lru_cache(None)
def calibration():
    import json
    a=json.loads(INP.read_bytes())['ultra211_files']
    for item in (SOURCE,LR):
        assert hashlib.sha256(item.read_bytes()).hexdigest()==a[str(item.relative_to(TOP))]['sha256']
    return pd.read_csv(SOURCE)
def physical(x,law):
    a,col=LAWS[law]
    g=calibration()
    g=g[g.age_gyr==a].sort_values('mass_msun')
    assert g.mass_msun.min()<=x.min()<=x.max()<=g.mass_msun.max()and g.mass_msun.is_unique
    def prop(v):return np.interp(x,g.mass_msun,g[v])
    return dict(r=prop('R2_Rsun'),t=prop('Teff2_K'),dg=prop('dG_'+col),
        kp=prop('dKp_'+col),dk=prop('dKs_'+col),di=prop('di_P1_'+col))
