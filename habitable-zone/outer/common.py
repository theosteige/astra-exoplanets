"""Shared paths and Kopparapu et al. 2014 Table 1, 1 Earth mass."""
from pathlib import Path
import os, sys, numpy as np, pandas as pd, hashlib, datetime, json
P=Path(os.environ.get('P', 'previous'))
sys.path.insert(0,str(P/'.deps'))
R=P/'results'; D=P/'data'; C=P/'ref'
def sha(b):return hashlib.sha256(b).hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def fluxes(teff):
    t=np.array(teff)-5780.
    return np.array([np.polynomial.polynomial.polyval(t,c) for c in [
      (1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15),
      (1.107,1.332e-4,1.580e-8,-8.308e-12,-1.931e-15),
      (.356,6.171e-5,1.698e-9,-3.198e-12,-5.575e-16),
      (.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16)]])
def hz(rad,mass,teff):
    return 365.2568983*np.power((np.array(rad)**2*(np.array(teff)/5772.)**4)/fluxes(teff),.75)*np.array(mass)**(-.5)
def flux_at(p,rad,mass,teff):
    return rad**2*(teff/5772.)**4/(mass*(p/365.2568983)**2)**(2./3.)
def tau(rad,mass):
    return .07560*rad*mass**(-1./3.)
def phase(t,p,e):return (t-e)-p*np.rint((t-e)/p)
def mad(x):return 1.4826*np.median(np.abs(x-np.median(x)))
