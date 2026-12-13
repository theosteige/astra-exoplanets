"""Export the conditional three-transit model and retained chain coordinates.

Only the original model coordinates and log densities are copied. The portable
model rebuilds all reported quantities without the original tables.
"""
from tic425_release import A,D,extracts
from tic425_joint import ensemble,JT,limb
import shutil,json,numpy as np,pandas as pd
def main():
    a=ensemble('rotation')
    keys=list(a.columns[:23])
    assert keys[-1]=='esin2' and list(a.seed.unique())==[143010,143011,143012,143013]
    z=dict(coord=a[keys].to_numpy(),names=np.asarray(keys),seed=a.seed.to_numpy(),lp=a.logp.to_numpy())
    np.savez_compressed(A/'joint.npz',**z)
    (A/'noise').mkdir(exist_ok=True)
    for s in [13,27,67,92,94]:
        for src in ['pdc','sap']:
            f=JT.parent/'activity'/f'{s}_{src}_rot_0_6.json'
            shutil.copyfile(f,A/'noise'/f.name)
    for seed in a.seed.unique():
        f=JT/f'rotation_{seed}.json';shutil.copyfile(f,A/'noise'/f.name)
    shutil.copyfile('src/visit_kernel.cpp',D/'visit_kernel.cpp')
    f=D/'model.py'
    text='''"""Three-clock fit code extracted by src/tic425_release_fit.py.

The original camera data are rebinned and the full inverse-covariance
projection is rebuilt each time. Pre-estimated whole-sector noise parameters
are held fixed except when explicitly re-estimating them. The C++ kernel
evaluates the projected separations by solving Kepler's equation.
"""
from measure import *
from search import mad
from math import pi,exp,sin,sqrt,log,cos,asin,isfinite
from scipy.ndimage import median_filter
from scipy.optimize import minimize
from scipy.special import ndtri
from scipy.stats import rankdata
import ctypes as ct,os,subprocess,shutil,tempfile,math
from astropy.constants import R_earth,R_sun,GM_sun,au
HERE=None
AC=A/'noise'
SALL=[13]+SECS
PI=math.pi
def limb():
    # Interpolation on the original grid at 4840 K, log g 4.60, [M/H] -0.03.
    return np.asarray('''+str(limb().tolist())+''')
def setup(directory,refit=False):
    global HERE,AC
    HERE=Path(directory)
    shutil.copyfile(A.parent/'visit_kernel.cpp',HERE/'visit_kernel.cpp')
    if refit:
        AC=HERE/'noise'
        AC.mkdir(exist_ok=True)
'''
    text+=extracts('hip_host_evidence',constants=['AR','RE'])
    text+=extracts('hip_chain','rhat quant values'.split())
    text+=extracts('hip_phot',['duration'])
    text+=extracts('tic425_leo',['others_k','residual'])
    text+=extracts('hip_visit_kernel',['kernel','dbl']).replace('def kernel():','def fastkepler():')
    text+=extracts('tic425_activity','series kernel gram likelihood fit'.split())
    text+=extracts('tic425_joint','observed Wave Fold summary_draws'.split())
    text+=extracts('tic425_phase','model normalize stats qr summary phases combine'.split())
    f.write_text(text)
    print('export',len(a),'draws',len(text),'chars')
if __name__=='__main__':main()
