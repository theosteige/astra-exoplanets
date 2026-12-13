"""Export small portable light-curve inputs and the exact period-search functions.

Run from the repository root in the analysis environment after verifying the
discovery lock. A fresh checkout can instead use release/TOI-2215/reproduce.py.
"""
from tic425_phot import *
import ast,inspect,shutil,hashlib
D=Path("release/TOI-2215")
A=D/'inputs'
A.mkdir(parents=True,exist_ok=True)

def extracts(script, funcs=(),constants=()):
    path=Path("src")/(script+".py");text=path.read_text()
    lines=text.splitlines(keepends=True)
    res=['# From '+str(path)+'\n']
    needed=set(funcs)|set(constants)
    for n in ast.parse(text).body:
        if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id in constants:
            res.append(''.join(lines[n.lineno-1:n.end_lineno])+'\n')
            needed.remove(n.targets[0].id)
        if isinstance(n,(ast.FunctionDef,ast.ClassDef)) and n.name in funcs:
            begin=min([n.lineno]+[d.lineno for d in n.decorator_list])
            res.append(''.join(lines[begin-1:n.end_lineno])+'\n')
            needed.remove(n.name)
    if needed:raise ValueError(str(needed))
    return ''.join(res)
def methods():
    search='''"""Unmodified search routine excerpts, exported by src/tic425_release.py.

Set HERE, ROOT and WD to separate temporary working directories before
calling kernel or screen. Provide sector dictionaries to prepare.
"""
import ctypes as ct,os,subprocess
from functools import lru_cache
from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import uniform_filter1d,maximum_filter1d
R=Path(__file__).resolve().parent/'inputs'
CURVE=R
'''
    search+=extracts('bls',['tau'])
    search+=extracts('prepare','mad delta catalogue signals shape_k smooth flatten binphot prepare'.split())
    search+=extracts('sparsegrid',['kernel'],['BINS','NAMES'])
    search+=extracts('wide_search','tables win peaks screen'.split(),['WIDTHS'])
    (D/'search.py').write_text(search)
    shutil.copyfile('src/sparsegrid.cpp',D/'sparsegrid.cpp')
    measure='''"""Discovery-stage functions exported by src/tic425_release.py.

This portable loader supplies the exact measured exposure columns, metadata
and pre-holdout model draws used below. The wrapper excludes the survey's
network, plotting and other target code.
"""
from pathlib import Path
from types import SimpleNamespace
from copy import copy
from functools import lru_cache
import json
import numpy as np,pandas as pd
from scipy.special import logsumexp,softmax
from scipy.linalg import solve_triangular
from celerite2 import terms,GaussianProcess,driver
import setuptools,batman
from search import delta,signals
A=Path(__file__).resolve().parent/'inputs'
metadata=json.loads((A/'sources.json').read_text())
models0=json.loads((A/'clocks.json').read_text())
def body(j):
    return SimpleNamespace(**models0[j])
@lru_cache(None)
def lc(t,s,mode='pdc'):
    assert t==T
    h=metadata[str(s)]
    with np.load(A/h['file']) as d: a=dict(d)
    field='SAP_FLUX' if mode=='sap' else h['corrected']
    x=a['TIME'].astype(float);y=a[field].astype(float)
    e=a.get(field+'_ERR',np.ones_like(x)).astype(float)
    q=a['QUALITY'];valid=np.isfinite(x+y+e)&(y>0)&(e>0)
    return SimpleNamespace(t=x,y=y,e=e,qual=q,ok=valid&(q==0),valid=valid,
       dt=h['exposure_day'],fac=h['sap_factor'] if mode=='sap' else 1.,
       s=s,a=a,mode=mode,lo=np.nanmin(x),hi=np.nanmax(x))
'''
    measure+=extracts('hip_phot',['transit'])
    measure+=extracts('hip_auxlikelihood','robust basis projector grid'.split())
    measure+=extracts('multi_series','block cycles vis'.split())
    measure+=extracts('multi_residual','template getcurve joint'.split())
    measure+=extracts('tic425_fit',['masks'],['T','SECS','params'])
    measure+=extracts('tic425_pixels','models events'.split())
    measure+=extracts('tic425_phot','region allvis'.split())
    (D/'measure.py').write_text(measure)
def bundle():
    data=[forecast(),samples(1),samples(2)]
    m=[]
    for j in range(3):
        q=body(j)
        m.append({k:float(getattr(q,k)) for k in 'epoch period days k b u v depth'.split()})
    (A/'clocks.json').write_text(json.dumps(m,indent=2)+'\n')
    rng=np.random.default_rng(291103)
    sel='epoch period days k b u v depth'.split()
    draws={str(j):q.iloc[rng.integers(len(q),size=2048)][sel].to_numpy(float) for j,q in enumerate(data)}
    np.savez_compressed(A/'pretest_draws.npz',**draws,fields=np.asarray(sel))
    # Remove only the absolute local prefix in the path to the seal script.
    lock=json.loads((HOME/'prediction.json').read_bytes())
    lock['sha256']={('src/tic425_lock.py' if k.endswith('/tic425_lock.py') else k):v for k,v in lock['sha256'].items()}
    (A/'prediction.json').write_text(json.dumps(lock,indent=1)+'\n')
    f=Path('results/known.csv').read_text().splitlines()
    (A/'known.csv').write_text('\n'.join([f[0]]+[x for x in f if x.startswith(str(T)+',')])+'\n')
    sources={}
    for s in SECS+[13]:
        v=lc(T,s);q=lc(T,s,'sap');c='KSPSAP_FLUX' if s==13 else 'PDCSAP_FLUX'
        cols=['TIME','QUALITY',c,c+'_ERR','SAP_FLUX','SAP_FLUX_ERR']
        arr={k:v.a[k] for k in cols if k in v.a}
        tmp=A/f's{s:04d}.npz'
        np.savez_compressed(tmp,**arr)
        f=Path(f'data/sparse/{T}/qlp-s0013.fits.json') if s==13 else cache(T,s).with_suffix('.json')
        x=json.loads(f.read_text())
        h=dict(file=tmp.name,url=x.get('archive_url',x.get('url')),archive_sha256=x.get('archive_sha256',x.get('sha256')),
           exposure_day=v.dt,sap_factor=q.fac,corrected=c,photometry='QLP' if s==13 else 'SPOC',sector=s,exposures=len(v.t))
        assert h['url'] and h['archive_sha256']
        sources[s]=h
    (A/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')
    for f in ['predictions.csv','depths.csv','event_profiles.csv','joint/summary.csv','phase/tcurve_0.csv']:
        if (HOME/f).exists():shutil.copyfile(HOME/f,D/'checks'/Path(f).name)
    print('Packaged',sum(x['exposures'] for x in sources.values()),'measurements')
if __name__=='__main__':
    methods()
    bundle()
