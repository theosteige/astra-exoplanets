"""Retrieve compact slices of public MIST v1.2 stellar model grids from mist.science.
Only materialize cool main sequence and early turnoff, with enough margin
for interpolation near the temperature, luminosity and distance of HIP 8152.
"""
from pathlib import Path
from datetime import datetime,timezone
import requests, tarfile, sys, re, json, io, hashlib
import pandas as pd, numpy as np
MIST=Path('ref/mist')
MIST.mkdir(parents=True,exist_ok=True)
USE='EEP log10_isochrone_age_yr initial_mass star_mass log_Teff log_g log_L [Fe/H]_init [Fe/H] Bessell_B Bessell_V 2MASS_J 2MASS_H 2MASS_Ks Tycho_B Tycho_V TESS Gaia_G_EDR3 Gaia_BP_EDR3 Gaia_RP_EDR3 phase'.split()
class Stream:
    def __init__(self,file):
        self.n=0
        self.h=hashlib.sha256()
        self.file=file
    def read(self,n):
        b=self.file.read(n)
        self.n+=len(b)
        self.h.update(b)
        return b
def fetch(spin):
    url=f'https://mist.science/data/tarballs_v1.2/MIST_v1.2_vvcrit{spin}_UBVRIplus.txz'
    slc=MIST/f'grid_{spin}.parquet'
    if slc.exists() and slc.with_suffix('.json').exists():return
    print(url,flush=True)
    with requests.get(url,stream=True,timeout=240) as r:
        r.raise_for_status()
        src=Stream(r.raw)
        meta=dict(url=url,access=datetime.now(timezone.utc).isoformat(),members={})
        frames=[]
        with tarfile.open(mode='r|xz',fileobj=src,bufsize=2**18) as f:
            for item in f:
                m=re.search('feh_([mp])([0-9.]+)_afe_p0.0',item.name)
                if m is None:continue
                feh=float(m[2])*(-1 if m[1]=='m' else 1)
                print('FeH',feh,src.n//1000000,'MB',flush=True)
                if not -.80<=feh<=.51:continue
                b=f.extractfile(item).read()
                meta['members'][item.name]=dict(size=len(b),sha256=hashlib.sha256(b).hexdigest())
                header=next(s for s in b[:8000].decode().splitlines() if s.startswith('# EEP '))[1:].split()
                data=pd.read_csv(io.BytesIO(b),sep=r'\s+',comment='#',names=header,usecols=USE)
                assert np.max(np.abs(data['[Fe/H]_init']-feh))<.0001
                df=data[data['log10_isochrone_age_yr'].between(8.35,10.21)&data.initial_mass.between(.093,1.42)&(data.log_g>3.43)&(data.phase<=2)].copy()
                assert len(df)>100
                frames.append(df)
                del b
        while src.read(2**18):pass
        assert int(r.headers.get('Content-Length',src.n))==src.n
        meta.update(size=src.n,sha256=src.h.hexdigest())
    d=pd.concat(frames,ignore_index=True)
    d.to_parquet(slc,index=False)
    slc.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(slc,len(d),meta['sha256'],flush=True)
if __name__=='__main__':
    for q in sys.argv[1:]:fetch(q)

