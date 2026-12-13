"""Cache original-file hashes and relevant TGLC time series, enforcing S1–55 only."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import hashlib, io, json, os, time, sys, datetime, gzip, threading, shutil
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from astropy.io import fits
import numpy as np
import pandas as pd

B=Path('train');B.mkdir(exist_ok=True)
TLS=threading.local()
def sessions():
    if not hasattr(TLS,'s'):
        s=requests.Session()
        s.headers.update({'User-Agent':'CoolDwarfResearch/1.0 (cached public astronomical light curves)'})
        s.mount('https://',HTTPAdapter(max_retries=Retry(total=2,backoff_factor=.9,status_forcelist=[429,500,502,503,504])))
        TLS.s=s
    return TLS.s
def url(g,sec,cam,ccd):
    assert 1<=sec<=55
    stem=str(g)[:14].zfill(16)
    directory='/'.join(stem[i:i+4] for i in range(0,16,4))
    return f'https://archive.stsci.edu/hlsps/tglc/s{sec:04d}/cam{cam}-ccd{ccd}/{directory}/hlsp_tglc_tess_ffi_gaiaid-{g}-s{sec:04d}-cam{cam}-ccd{ccd}_tess_v1_llc.fits'
def put(path,data):
    p=path.with_suffix('.writing');p.write_bytes(data);p.replace(path)
def sha_b(x):return hashlib.sha256(x).hexdigest()
def parse(raw,g,s,c,h):
    assert raw.startswith(b'SIMPLE') and len(raw)%2880==0
    with fits.open(io.BytesIO(raw),memmap=False) as f:
        ph=f[0].header;th=f[1].header
        assert int(ph['GAIADR3'])==g and int(ph['SECTOR'])==s
        assert ph['CAMERA']==c and ph['CCD']==h
        assert th['BJDREFI']==2457000 and th['TIMESYS']=='TDB'
        info={k:ph.get(k) for k in ['TICID','TESSMAG','GAIADR3','SECTOR','CAMERA','CCD','RA_OBJ','DEC_OBJ']}
        info.update({k:th.get(k) for k in ['XPTIME','NEAREDGE','CPSF_ERR','CAPE_ERR','TSTART','TSTOP']})
        data=f[1].data
        # Full precision floats retained. Raw TESS/TGLC flags combined; zero only if both were zero.
        arr=np.rec.fromarrays([data['time'].astype('f8'),data['cal_aper_flux'].astype('f4'),data['cal_psf_flux'].astype('f4'),((data['TESS_flags']!=0).astype('u1')+2*(data['TGLC_flags']!=0).astype('u1'))],names='t,a,p,f')
    return arr,info
