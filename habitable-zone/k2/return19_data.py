"""Retrieve only specifically released C19 MAST light-curve products after a remote timestamp."""
from pathlib import Path
import io,json,gzip,sys,shutil,time
import numpy as np
import pandas as pd
from astropy.io import fits
from acquire import A,sha,stamp,session
from check_products import address
from coherent_data import offline
from nearby_catalog import pin
from return19_catalog import DEST,CASES,SIZE

ARC=A/'return19'
OUT=Path('findings/return19')
LOCK=DEST/'registration.json'
COLUMNS='CADENCENO TIME PDCSAP_FLUX PDCSAP_FLUX_ERR SAP_FLUX SAP_QUALITY POS_CORR1 POS_CORR2'.split()
ACTIVE=None
COMP='9f4069db5f2a1077b38be7d6e8d22097d5a6322a884b8e01138c53d143de4b38'
DISC='003304a04ce8ba50a13b153d1abd6eebbc18f5a953cade2c9da900d240c6d6e7'


def encoded(d):
    def clean(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x))
    return (json.dumps(d,default=clean,allow_nan=False,sort_keys=True,indent=2)+'\n').encode()


def inputs():
    assert sha((DEST/'sample.csv').read_bytes())==COMP
    obs=pd.read_csv(DEST/'sample.csv',dtype={'Gaia':str})
    tests=pd.read_csv(DEST/'targets.csv',dtype={'Gaia':str})
    assert set(tests.epic)==set(CASES)and len(tests)==2 and set(tests.role)=={'test'}
    assert set(obs.host)==set(CASES)and len(obs)==40 and set(obs.role)=={'comparison'}
    assert obs.groupby('host').size().eq(SIZE).all() and obs.groupby('host').same_channel.sum().min()>=7
    assert (obs.guard_min>=315.).all()and(obs.tail19_arcsec>=315.).all()
    x=pd.concat([obs,tests],ignore_index=True)
    assert x.epic.is_unique and x.tid.is_unique and set(x.campaign)=={19}
    for v in x.itertuples():
        assert address(v.epic,19,'mast')==v.source
    return x


def verify(digest):
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    raw=LOCK.read_bytes()
    assert len(digest)==64 and sha(raw)==digest
    d=json.loads(raw)
    assert d['cases']==list(CASES)and d['campaign']==19 and d['discovery']==DISC
    for k,v in d['files'].items():
        if sha(Path(k).read_bytes())!=v:raise ValueError('Changed file '+k)
    return inputs()


def extract(b,entry):
    with fits.open(io.BytesIO(b),memmap=False)as h:
        a,m=h[0].header,h[1].header
        assert int(a['KEPLERID'])==entry.epic and int(a['CAMPAIGN'])==19
        assert m['TIMESYS']=='TDB' and int(m['BJDREFI'])==2454833
        assert int(a['CHANNEL'])==entry.channel19
        f=h[1].data
        idx=(f['CADENCENO']>=167743)&(f['CADENCENO']<=168097)
        s={k:np.asarray(f[k])[idx].copy()for k in COLUMNS}
        assert 150<len(s['TIME'])<=355 and np.all(np.diff(s['CADENCENO'])>0)
        t=s['TIME'][np.isfinite(s['TIME'])]
        assert len(t)>120 and np.all(np.diff(t)>0) and 3536.42<t.min()<t.max()<3543.88
        return s


def acquire(entry,seal,online=False):
    if (seal,online)!=ACTIVE:raise ValueError('Use only stage after registration verification')
    e=int(entry.epic);assert e in set(inputs().epic) and int(entry.campaign)==19
    assert entry.source==address(e,19,'mast')
    ARC.mkdir(parents=True,exist_ok=True)
    path=ARC/f'{e}_c19.npz';meta=path.with_suffix('.json')
    if not path.exists():
        if meta.exists():raise ValueError('Incomplete cache '+str(e))
        if not online:raise FileNotFoundError(path)
        if shutil.disk_usage('.').free<12*1024**3+3000000:raise RuntimeError('Disk budget')
        url=entry.source
        alt='https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/url/missions/k2/'+url.split('/missions/k2/')[1]
        attempts=[]
        for source in (url,url,alt):
            start=stamp()
            try:
                with session().get(source,timeout=(12,50))as response:
                    response.raise_for_status();raw=response.content
                if not raw.startswith(b'SIMPLE')or len(raw)>1750000:raise ValueError('Not a long-cadence product')
                break
            except Exception as err:
                attempts.append(dict(utc=start,url=source,reason=type(err).__name__))
                time.sleep(.8)
        else:raise RuntimeError('Product unavailable '+str(e))
        end=stamp()
        data=extract(raw,entry)
        out=io.BytesIO();np.savez_compressed(out,**data);payload=out.getvalue()
        m=dict(epic=e,campaign=19,channel=int(entry.channel19),role=entry.role,seal=seal,
               url=source,primary=url,attempts=attempts,start_utc=start,end_utc=end,
               bytes=len(raw),sha256=sha(raw),extract=sha(payload),rows=len(data['TIME']))
        pin(path,payload);pin(meta,encoded(m))
    m=json.loads(meta.read_bytes())
    assert m['epic']==e and m['campaign']==19 and m['channel']==entry.channel19
    assert m['role']==entry.role and m['primary']==entry.source and m['seal']==seal
    assert m['extract']==sha(path.read_bytes())
    with np.load(path,allow_pickle=False)as h:
        assert set(h.files)==set(COLUMNS)
        x={k:h[k]for k in h.files}
    return x,m


def stage(seal,online):
    global ACTIVE
    x=verify(seal)
    if online:
        # Explicit clearance note is separate from the mathematical registration.
        release=(OUT/'release.txt').read_text()
        assert seal in release and 'Campaign 19'in release
    else:sys.addaudithook(offline)
    ACTIVE=(seal,online)
    data={};records=[]
    for row in x.itertuples():
        d,m=acquire(row,seal,online)
        data[row.epic]=d;records.append(m)
        print(row.epic,row.role,m['rows'],m['sha256'],flush=True)
    assert len(data)==42 and set(data)==set(x.epic)
    p=OUT/'receipts.json'
    ACTIVE=None
    if p.is_file():
        earlier=json.loads(p.read_bytes());assert len(earlier)==len(records)
        for before,current in zip(earlier,records):
            for k in ('epic','campaign','channel','role','seal','primary','bytes','sha256','rows'):
                assert current[k]==before[k],(k,current['epic'])
    else:pin(p,encoded(records))
    return x,data,sha(p.read_bytes())
