"""Export velocity sensitivity checks after exporting joint model inputs."""
from tic425_release import D,extracts
import shutil
def main():
    shutil.copyfile("results/tic425561347/chiron/orderboot.csv",D/'checks/chiron/orderboot.csv')
    text='''"""Conditional velocity upper limits. No measured planet mass."""
from fit import *
from math import pi
from astropy.constants import M_sun,M_jup,G as Grav
from scipy.special import logsumexp
from scipy.integrate import cumulative_trapezoid
HOME=ROOT/'checks'
'''
    text+=extracts('tic197_gaia',['kepler','amplitude'],['C'])
    text+='''def data():
    g=pd.read_csv(HOME/'mass/gaia.csv')
    g=g[g.valid&np.isfinite(g.bjd_tdb+g.rv+g.rv_error)&(g.rv_error>0)]
    c=pd.read_csv(HOME/'chiron/epochs.csv')
    d=pd.read_csv(HOME/'chiron/orderboot.csv').delta
    return g,c,float(d.median()),float(d.std())
'''
    text+=extracts('tic425_mass',['geometry','loglike'],['JM'])
    text+="""
def limits(h):
    global ensemble
    _,a,_=posterior(h)
    ensemble=lambda name:a
    obs=geometry()
    saved=pd.read_csv(HOME/'mass/summary_rotation.csv')
    for row in saved.itertuples():
        result,curve=loglike(obs,gjit=row.gjit,floor=row.floor,outer=row.j,trend=row.trend,nuis=row.nuis,diff=row.diff)
        require(abs(row.m95-result['m95'])<.0001,'velocity mismatch '+row.test)
        if row.test in ['gaia','tenth','third','one','freeK']:
            print(f"{row.test:7s}   conditional 95% ceiling {result['m95']:.2f} Jupiter masses")
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        f.setup(d)
        limits(f.Fold())
"""
    (D/'velocity.py').write_text(text)
if __name__=='__main__':main()
