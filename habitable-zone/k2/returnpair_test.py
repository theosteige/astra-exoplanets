"""Run both C16 tests as one immutable family after an independent checkpoint.

An offline replay is the default. New access requires --open and the confirmed
private commit or --restore with previously recorded public-source digests.
"""
import argparse,gzip,io,json,math,re,shutil,time
from pathlib import Path
import numpy as np,pandas as pd
from astropy.io import fits
from anchored_model import match
from acquire import sha,session,stamp,retrieve
from everest_prefix import prefix
from nearby_catalog import pin
from returnpair_register import EPICS,SOURCES,verify,storage,urls,encode,empty,SEAL,OUT
from returnpair_predict import data,TRIALS,read_draws,emit
from returnpair_quality import extract_status,read_status
from returnpair_score import rivals
from returnpair_clean import score,evaluate
from returnpair_band import OPT,MASK
from search import CAD,series
PROOF=OUT/'authorization.json';INVENTORY=OUT/'receipts.json'
ACTIVE=False
BASIC=1130799|8192|2048

def clearance(digest,commit,restore):
    global ACTIVE
    doc=verify(digest)
    if commit is not None:
        if not re.fullmatch('[0-9a-f]{40}',commit):raise RuntimeError('Supply the independently confirmed checkpoint')
        if INVENTORY.exists():raise RuntimeError('Already executed. Use offline replay or --restore.')
        if not PROOF.exists():
            empty()
            pin(PROOF,encode(dict(utc=stamp(),registration_sha256=digest,seal=sha(SEAL.read_bytes()),checkpoint=commit,
                                    scope='Two C16 targets. Only FCOR prefix, K2SFF default, and standard TIME and SAP_QUALITY.')))
    old=json.loads(PROOF.read_bytes())
    assert old['registration_sha256']==digest and old['seal']==sha(SEAL.read_bytes())
    if commit is not None:assert old['checkpoint']==commit
    if restore and not INVENTORY.exists():raise RuntimeError('No archived digests')
    if (commit is not None or restore)and shutil.disk_usage('.').free<12.25*2**30+5.e6:raise RuntimeError('Working space floor')
    ACTIVE=True
    return doc

def obtain(e,k,online):
    if not ACTIVE or e not in EPICS or k not in SOURCES:raise RuntimeError('Unallocated')
    url=urls(e)[k];path,note=storage(e,k)
    if path.exists()and note.exists():
        v=json.loads(note.read_bytes())
        b=path.read_bytes()
        if k=='K2SFF':
            b=gzip.decompress(b)
            assert v['epic']==e and v['camp']==16 and v['mode']=='test'and v['url'].split('/')[-1]==url.split('/')[-1]
            assert sha(b)==v['sha256']and len(b)==v['size']
        else:
            assert v['epic']==e and v['campaign']==16 and v['source']==k and v['primary']==url
            if k=='FCOR':b=gzip.decompress(b)
            assert sha(b)==v['saved_sha256']and len(b)==v['saved_size']
        return b,v
    if not online:raise FileNotFoundError(path)
    if shutil.disk_usage('.').free<12.25*2**30+2.e6:raise RuntimeError('Working space floor')
    if k=='K2SFF':
        b,v=retrieve(e,16,'test',verifier=lambda a,c:ACTIVE and a==e and c==16)
        assert v['url'].split('/')[-1]==url.split('/')[-1] and v['camp']==16 and sha(b)==v['sha256']
        return b,v
    headers={'Accept-Encoding':'identity'}
    if k=='FCOR':headers['Range']='bytes=0-749999'
    mirror=url.replace('https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/').replace(
        'https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/')
    errors=[]
    for u in (url,mirror):
        before=stamp()
        try:
            with session().get(u,headers=headers,stream=True,timeout=(13,50))as r:
                r.raise_for_status()
                if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes 0-')
                blob=r.raw.read(750000 if k=='FCOR'else 1500000)
                if k=='FCOR':
                    b=prefix(blob);size=len(b);original=sha(b);detail=dict(first_table_only=True)
                else:
                    # Parse only a binary projection and discard the raw bytes.
                    size=len(blob);original=sha(blob);b,detail=extract_status(blob,e)
                del blob
                v=dict(epic=e,campaign=16,source=k,primary=url,url=r.url,start=before,end=stamp(),
                     status=r.status_code,sha256=original,size=size,saved_sha256=sha(b),saved_size=len(b),
                     details=detail,failed_attempts=errors)
        except Exception as ex:
            errors.append(dict(url=u,start=before,end=stamp(),error=type(ex).__name__));time.sleep(1.8)
            continue
        pin(path,gzip.compress(b,mtime=0)if k=='FCOR'else b);pin(note,encode(v))
        return b,v
    raise RuntimeError(str(errors))

def unpack(e,raw):
    # The standard status product contains exactly two arrays. The FCOR
    # product supplies the primary flux and the default SFF file the check.
    tf,qf=read_status(raw['STATUS'])
    a,b=series(raw['K2SFF'])
    with fits.open(io.BytesIO(raw['FCOR']),memmap=False)as hd:
        h=hd[0].header;w=hd[1].header;tab=hd[1].data
        if h.get('KEPLERID'):assert int(h['KEPLERID'])==e
        if h.get('CAMPAIGN'):assert int(h['CAMPAIGN'])==16
        assert int(w['BJDREFI'])==2454833 and w['TIMESYS']=='TDB'
        t=tab['TIME'].astype(float);y=tab['FCOR'].astype(float);q=tab['QUALITY'].astype(int)
    good=np.isfinite(t+y)&(y>0.)
    t=t[good];y=y[good];q=q[good]
    assert np.all(np.diff(t)>0) and 3250.<t.min()<t.max()<3350.
    iq,dq=match(t,tf);isf,ds=match(t,a)
    both=(abs(dq)<.0001)&(abs(ds)<.0001)
    assert len(set(iq[both]))==sum(both)and len(set(isf[both]))==sum(both)
    flags=q|qf[iq]
    keep=both&((flags&BASIC)==0)
    assert keep.sum()>=300
    joint=t[keep];f=(y[keep]/np.median(y[keep])-1.)*1.e6;s=b[isf[keep]]
    resets=np.unique(np.r_[tf[(qf&1572864)!=0],t[(q&1572864)!=0],.5*(joint[1:]+joint[:-1])[np.diff(joint)>1.5*CAD]])
    flag_times=np.unique(np.r_[tf[(qf&OPT)!=0],t[(q&OPT)!=0]])
    meta=dict(epic=e,fc_time=len(t),status_time=len(tf),sff_time=len(a),matched=int(sum(both)),retained=len(joint),
              primary_optimum=int(sum((q[keep]&OPT)>0)),status_optimum=int(sum((qf[iq[keep]]&OPT)>0)),
              any_optimum=int(sum((flags[keep]&OPT)>0)),any_mask=int(sum((flags[keep]&MASK)>0)),
              max_difference=float(max(max(abs(ds[keep])),max(abs(dq[keep])))),first=float(joint[0]),last=float(joint[-1]))
    return dict(FCOR=(joint,f,resets),K2SFF=(joint,s,resets)),flags[keep],flag_times,meta

def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:compare(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):compare(x,y)
    elif isinstance(a,float):
        assert math.isclose(a,b,abs_tol=1.e-6,rel_tol=2.e-8),(a,b)
    else:assert a==b,(a,b)
def main(lock,commit=None,restore=False):
    doc=clearance(lock,commit,restore)
    online=bool(commit or restore)
    prior=json.loads(INVENTORY.read_bytes())if INVENTORY.exists()else None
    obtained={};payload={}
    for e in EPICS:
        obtained[str(e)]={};payload[e]={}
        for k in SOURCES:
            if online and not storage(e,k)[0].exists():time.sleep(1.8)
            b,m=obtain(e,k,online)
            if prior is not None:
                expected=prior[str(e)][k]
                assert expected['sha256']==m['sha256']and expected['size']==m['size']
                if k=='STATUS':assert sha(b)==expected['saved_sha256']
            payload[e][k]=b;obtained[str(e)][k]=m
    if prior is None:
        if not commit:raise RuntimeError('No initial release')
        pin(INVENTORY,encode(obtained))
    # Acquire both targets before any statistical results are computed.
    rows=[];allr={}
    for q in data()[0].query('role=="primary"').itertuples():
        e=q.epic
        assert q.key==doc['targets'][str(e)]['key']and q.key in TRIALS
        observations,flags,flag_times,metadata=unpack(e,payload[e])
        d=score(observations,flags,read_draws()[q.key],rivals(q),flag_times=flag_times)
        v=evaluate(d)
        allr[str(e)]=dict(epic=e,key=q.key,metadata=metadata,scores=d,decision=v)
        rows.extend(dict(epic=e,key=q.key,**row)for row in v['rows'])
    blob=encode(allr);dest=OUT/'verdict.json'
    if dest.exists():compare(json.loads(dest.read_bytes()),json.loads(blob))
    elif commit:
        pin(dest,blob);emit(OUT/'summary.csv',pd.DataFrame(rows))
    else:raise RuntimeError('Missing original adjudication')
    for r in rows:
        print(r['key'],r['sign'],r['outcome'],r.get('phase_z'),r.get('family_rank'),r.get('n'),r.get('log_main'))
    print('Decision digest',sha(dest.read_bytes()))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('registration')
    q=p.add_mutually_exclusive_group();q.add_argument('--open',metavar='VERIFIED_REMOTE_SHA');q.add_argument('--restore',action='store_true')
    a=p.parse_args();main(a.registration,a.open,a.restore)
