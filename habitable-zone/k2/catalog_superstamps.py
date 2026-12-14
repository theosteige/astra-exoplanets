"""Static source and assignment metadata for K2 campaigns 5, 16 and 18.

Only parses filenames from the MAST bulk text lists. It never executes them.
No script, time series, pixel array or finding chart is opened as data.
"""
import csv
import gzip
from pathlib import Path
import json
import re
import sys
import requests
from acquire import sha,stamp
from nearby_catalog import pin

ROOT='https://archive.stsci.edu/hlsps/'
OUT=Path('design/superstamp')
COORDS={'m44':(130.1,19.6667,1.42),'m67':(132.825,11.900,.50)}
LEDGER={}


def fetch(key,url,params=None):
    r=requests.get(url,params=params,timeout=(12,80),headers={'User-Agent':'K2MetadataStudy/1.0'})
    r.raise_for_status()
    b=r.content
    LEDGER[key]=dict(url=r.url,sha256=sha(b),bytes=len(b),utc=stamp())
    print(key,r.status_code,len(b),flush=True)
    return b


def save(key,body):
    # Never replace an archived metadata snapshot.
    path=OUT/(key+'.txt.gz');pin(path,gzip.compress(body,compresslevel=6,mtime=0))
    print(key,'compressed bytes',path.stat().st_size,flush=True)


def build():
    OUT.mkdir(exist_ok=True,parents=True)
    for c in (5,16,18):
        key=f'k2sff_{c:02}'
        url=ROOT+f'k2sff/download_scripts/hlsp_k2sff_k2_lightcurve_c{c:02}_kepler_v1_bulk-dl-llc.sh'
        h=fetch(key,url)
        ids=sorted(set(re.findall(rb'lightcurve_(\d{9})-c%02d_kepler'%c,h)))
        assert len(ids)>12000
        save(key,b'\n'.join(ids)+b'\n')
    for name in ('m44','m67-c13','m67-c14'):
        key='psfk2_'+name
        h=fetch(key,ROOT+f'psfk2/c05/{name[:3]}/hlsp_psfk2_k2_lightcurve_{name}_kepler_v1_catalog.txt')
        # Positions are J2000. Only keep source coordinates and zero-based
        # column indices from the input catalog. Index is for audit, not EPIC.
        lines=[line.split()for line in h.splitlines()if line.strip()and not line.startswith(b'#')]
        assert all(len(row)>=11 and 126<float(row[0])<136 and 8<float(row[1])<24 for row in lines)
        save(key,b'\n'.join(b' '.join(row[:2])for row in lines)+b'\n')
    for name,(a,d,radius)in COORDS.items():
        key='gaia_'+name
        params={'-source':'I/355/gaiadr3','-out':'Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,RUWE,Gmag,BP-RP,RPmag,Teff',
            '-out.max':'unlimited','-c':f'{a} +{d}','-c.rd':radius,'Gmag':'<19.1','BP-RP':'>1.50','Plx':'>0.80'}
        h=fetch(key,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params)
        rows=[x for x in h.splitlines()if re.match(rb'^\s*[0-9]{12,20}\t',x)]
        assert len(rows)>100
        save(key,b'\n'.join(b'\t'.join(z.strip()for z in v.split(b'\t'))for v in rows)+b'\n')
    pin(OUT/'sources.json',(json.dumps(LEDGER,indent=2)+'\n').encode())


if __name__=='__main__':build()
