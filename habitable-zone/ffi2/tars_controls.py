"""Compare TARS and TGLC on the same six previously opened control light curves in S1-55."""
from geography import OLD,F,read,sha,utc
import csv,pathlib,io,json,sys,gzip,os,threading
from pathlib import Path
import numpy as np,requests
from astropy.io import fits
from urllib3.util.retry import Retry
from requests.adapters import HTTPAdapter
import hashlib
from concurrent.futures import ThreadPoolExecutor
from tars_probe import url
C=Path('controls');C.mkdir(exist_ok=True)
tls=threading.local()
def session():
    if not hasattr(tls,'r'):
        r=requests.Session();r.mount('https://',HTTPAdapter(max_retries=Retry(total=2,backoff_factor=.85,status_forcelist=[429,500,502,503,504])))
        r.headers.update({'User-Agent':'ArchivalCoolDwarfs/1.1 (cached MAST research light curves)'})
        tls.r=r
    return tls.r
def parse(data,g,s,c,h,t,ra=None,dec=None):
    with fits.open(io.BytesIO(data),memmap=False)as hdu:
        q=hdu[0].header
        assert int(q['TICID'])==t and q['SECTOR']==s and q['CAMERA']==c and q['CCD']==h
        if ra is None or dec is None:
            r=next(row for row in __import__('itertools').islice(csv.DictReader(open(F/'cohort.csv')),6)if int(row['source_id'])==g)
            ra,dec=float(r['ra']),float(r['dec'])
        # Some TARS FITS headers round Gaia IDs to decimal scientific notation.
        sep=np.hypot((q['RA_TARG']-ra)*np.cos(np.radians(dec)),q['DEC_TARG']-dec)*3600.
        assert sep<1.0 and abs(int(q['GAIADR3'])-g)<=max(5,1.e-14*g), (g,q['GAIADR3'],sep)
        a=hdu[1].data;arr=np.rec.fromarrays([a['time'].astype('f8'),a['flux'].astype('f4')],names='t,y')
        return arr,{k:q.get(k)for k in ['GAIADR3','TICID','TIMESYS','TSTART','TSTOP','HLSPNAME','TESSMAG','RA_TARG','DEC_TARG','XPOSURE','HLSPVER']}
def one(task):
    g,s,c,h,t=task;assert 1<=s<=55
    dest=C/f'{g}_{s}.fits.gz';meta=dest.with_suffix('.json')
    if meta.exists():return read(meta)
    u=url(t,s,c,h);a=dict(s=s,g=g,tic=t,c=c,h=h,url=u,utc=utc())
    try:
        r=session().get(u,timeout=(8,25));r.raise_for_status()
        ar,hd=parse(r.content,g,s,c,h,t)
        dest.write_bytes(gzip.compress(r.content,compresslevel=4,mtime=0))
        a.update(n=len(ar),header=hd,sha256=hashlib.sha256(r.content).hexdigest(),size=len(r.content),received=utc())
    except Exception as e:a['issue']=repr(e)[:180]
    meta.write_text(json.dumps(a,indent=1)+'\n')
    return a
def controls():
    rows={r['control']:r for r in csv.DictReader(open(F/'cohort.csv'))if r['control']!=''}
    stars={}
    for r in csv.DictReader(open(OLD/'results/ps_compact.csv')):
        if r['pl_name']in rows:
            g=int(rows[r['pl_name']]['source_id']);t=int(r['tic'])
            stars[g]=dict(tic=t,period=float(r['pl_orbper']),epoch=float(r['pl_tranmid'])-2457000,duration=float(r['pl_trandur'])/24,depth=float(r['depth']),name=r['pl_name'])
    assert len(stars)==6
    return stars
def jobs():
    stars=controls();tasks=[]
    for g,ctrl in stars.items():
        for s,rec in read(F/'train'/f'{g}.json')['sectors'].items():
            q=rec['header']
            assert int(q['TICID'])==ctrl['tic']
            tasks.append((g,int(s),q['CAMERA'],q['CCD'],ctrl['tic']))
    return tasks
def get():
    tasks=jobs();print(len(tasks),'previously seen control sectors only')
    with ThreadPoolExecutor(max_workers=3)as ex:
        for i,q in enumerate(ex.map(one,tasks)):
            print(i,q['g'],q['s'],q.get('n',0),q.get('issue',''))
if __name__=='__main__':get()
