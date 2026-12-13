"""Recover archived ESO Phase-3 spectra and CCF products. No extra epochs for the ESPRESSO files."""
from hip_spectra import *
from functools import lru_cache
from urllib.parse import quote
import numpy as np
ESODIR=SP/'eso'
ESODIR.mkdir(exist_ok=True,parents=True)
@lru_cache(None)
def exposures():
    return pd.read_csv('ref/eso_hip8152.csv').reset_index(drop=True)
def links(i):
    row=exposures().iloc[i]
    dest=SP/f'eso_link_{i}.xml'
    if dest.exists():data=dest.read_bytes()
    else:
        r=ses().get(row.access_url,timeout=(20,180));r.raise_for_status()
        data=r.content
    x=parse_single_table(io.BytesIO(data)).to_table().to_pandas()
    assert row.access_url.split('ID=')[-1]==x.ID.iloc[0]
    if not dest.exists():save(dest,data)
    return x
def product(i,cat='ccf'):
    row=exposures().iloc[i]
    q=links(i)
    tag={'s1d':'SCIENCE.SPECTRUM','ccf':'ANCILLARY.CCF'}[cat]
    if tag=='SCIENCE.SPECTRUM':s=q[q.semantics=='#this']
    else:s=q[q.eso_category==tag]
    assert len(s)==1,(i,len(s),tag)
    src=s.iloc[0]
    url=src.access_url
    assert url.startswith('https://dataportal.eso.org/dataPortal/file/') and int(src.content_length)<8e7,(i,url)
    fn=ESODIR/f'{row.instrument_name}_{i:02d}_{cat}.fits'
    if fn.exists():return fn
    buf=document(url,fn,lambda b:b[:6]==b'SIMPLE' and len(b)==int(src.content_length))
    with fits.open(io.BytesIO(buf),checksum=True) as a:
        assert all(h.verify_checksum()!=0 and h.verify_datasum()!=0 for h in a)
        hdr=a[0].header
        assert abs(hdr['MJD-OBS']-row.t_min)<.01
        print(i,row.instrument_name,cat,len(buf),hdr.get('OBJECT'),hdr.get('PROG_ID',hdr.get('ESO OBS PROG ID')),hdr.get('ESO QC CCF RV'),len(a),flush=True)
    return fn
def run(tags):
    for sel in tags:
        if sel=='more':
            q="SELECT TOP 2000 koaid,date_obs,utdatetime,koaimtyp,datlevel,progid,ra,dec,object,targname,exptime,propint,iodcon,iodin,iodout FROM koa_hires WHERE targname LIKE '%8152%'"
            a=adql('koa','hires_namematch',q)
            print(a[(a.targname=='HIP8152')&(a.iodin=='T')&(a.exptime>5)].shape)
            continue
        cat,lo,hi=sel.split(':')
        jobs=[(i,cat) for i in range(int(lo),int(hi))]
        print('failures',parallel(lambda j:product(*j),jobs,2),flush=True)
if __name__=='__main__':run(sys.argv[1:])

