"""Rebuild one disposable historical TGLC NPZ. Standalone, no local science cache required."""
from pathlib import Path
import csv,gzip,hashlib,io,json,sys,re
import numpy as np
from astropy.io import fits
import requests
BASE=Path(__file__).resolve().parent
def digest(x):return hashlib.sha256(x).hexdigest()
def checked(name):
    ref=json.loads((BASE/'index.json').read_text())['sha256'][name]
    b=(BASE/name).read_bytes()
    if digest(b)!=ref:raise ValueError('corrupt index '+name)
    return csv.DictReader(io.StringIO(gzip.decompress(b).decode()))
def parse_tglc(raw,g,s):
    with fits.open(io.BytesIO(raw),memmap=False)as hd:
        h=hd[0].header
        if int(h['GAIADR3'])!=g or int(h['SECTOR'])!=s:raise ValueError('wrong archive source or sector')
        a=hd[1].data
        return np.rec.fromarrays([a['time'].astype('f8'),a['cal_aper_flux'].astype('f4'),a['cal_psf_flux'].astype('f4'),(a['TESS_flags']!=0).astype('u1')+2*(a['TGLC_flags']!=0).astype('u1')],names='t,a,p,f')
def restore(g,dest=None):
    sid=str(g)
    entry=next(r for r in checked('train.csv.gz')if r['source_id']==sid)
    if entry['role']!='past_extraction':raise ValueError('not an eligible source')
    target=Path(dest)/f'{sid}.npz' if dest else None
    if target and target.exists():raise FileExistsError(target)
    source=[v for v in checked('public.csv.gz')if v['source_id']==sid]
    if len(source)!=int(entry['received']):raise ValueError('incomplete public sector inventory')
    sectors={};ses=requests.Session()
    for v in source:
        s=int(v['s'])
        if not 1<=s<=55:raise ValueError('sector outside original discovery interval')
        if '/tglc/'not in v['url']:raise ValueError('unexpected original collection')
        tail='/tglc/'+v['url'].split('/tglc/',1)[1]
        if not re.fullmatch(fr'/tglc/s{s:04d}/cam[1-4]-ccd[1-4]/(?:[0-9]{{4}}/){{4}}hlsp_tglc_tess_ffi_gaiaid-{g}-s{s:04d}-cam[1-4]-ccd[1-4]_tess_v1_llc[.]fits',tail):raise ValueError('invalid identifier')
        errors=[]
        for prefix in ['https://stpubdata.s3.amazonaws.com/mast/hlsp','https://archive.stsci.edu/hlsps']:
            try:
                res=ses.get(prefix+tail,timeout=(8,35));res.raise_for_status()
                if digest(res.content)!=v['sha256'] or len(res.content)!=int(v['bytes']):raise ValueError('public archive bytes changed')
                sectors[str(s)]=parse_tglc(res.content,g,s);break
            except Exception as error:errors.append(repr(error))
        if str(s)not in sectors:raise ValueError((g,s,errors))
    tmp=io.BytesIO();np.savez_compressed(tmp,**sectors)
    b=tmp.getvalue()
    if digest(b)!=entry['sha256']:raise ValueError('reconstructed NPZ digest differs. Check NumPy and zlib version.')
    if target:
        target.parent.mkdir(exist_ok=True,parents=True)
        with target.open('xb')as f:f.write(b)
    print('Verified against original bytes',g,len(sectors),len(b),digest(b),flush=True)
if __name__=='__main__':restore(int(sys.argv[1]),*sys.argv[2:])
