"""One first release after verification, then offline replay or digest-pinned recovery.

The ordinary invocation is offline. A new acquisition requires --open and the
verified private commit, after written clearance from the independent custodian.
"""
import argparse,shutil,time
from interval17_freeze import AUTH,RECEIPTS,PLAN,SEAL,TARGET,KEYS,S,verify,storage,origin
from interval17_guard import digest,pin,blob,sha
from interval17_quality import header,extract_status,read_status,test
from interval17_data import links,unpack,sff
from interval17_decide import both
from acquire import retrieve,stamp,session,LOCK
import re,gzip,json
ACTIVE=None
FLOOR=11.5*2**30+5*2**20
def room():
    if shutil.disk_usage('.').free<FLOOR:raise RuntimeError('Working-space floor. Resume without changing the registration.')
def prefix(b):
    h,j=header(b,0);t,k=header(b,j)
    if h['NAXIS']!=0 or t['XTENSION']!='BINTABLE'or t['EXTNAME']!='ARRAYS':raise ValueError('EVEREST header')
    n=int(t['NAXIS1'])*int(t['NAXIS2'])+int(t.get('PCOUNT',0));end=k+((n+2879)//2880)*2880
    if end>len(b):raise ValueError('Short time-series file')
    return b[:end]
def release(key,commit=None,restore=False):
    global ACTIVE
    verify(key)
    if commit:
        if restore or RECEIPTS.exists()or not re.fullmatch('[0-9a-f]{40}',commit):raise RuntimeError('Bad release request')
        room()
        if not AUTH.exists():
            origin()
            pin(AUTH,blob(dict(utc=stamp(),registration=key,seal=digest(SEAL),commit=commit,targets=list(TARGET),
               scope='C17 only. K2SFF default, EVEREST FCOR first table, mission TIME and SAP_QUALITY only.')))
    if not AUTH.is_file():raise RuntimeError('No independent release record')
    x=json.loads(AUTH.read_bytes())
    assert x['registration']==key and x['seal']==digest(SEAL)and x['targets']==list(TARGET)
    if commit:assert x['commit']==commit
    if not commit and not RECEIPTS.is_file():raise RuntimeError('No completed record. Resume only under the original authority.')
    rec=json.loads(RECEIPTS.read_bytes())if RECEIPTS.exists()else None
    if restore:
        if not rec or not (S/'sha256.json').is_file():raise RuntimeError('Require the original released adjudication')
        d=json.loads((S/'sha256.json').read_bytes())
        for f in (AUTH,RECEIPTS,S/'decision.json'):assert digest(f)==d[str(f)]
        room()
    ACTIVE=dict(key=key,when=x['utc'],online=bool(commit or restore),restore=restore,previous=rec)
def old(e,k):
    if ACTIVE is None or e not in TARGET or k not in KEYS:raise RuntimeError('Out of scope')
    return ACTIVE['previous'][str(e)][k]if ACTIVE['previous']else None
def get_bytes(e,k):
    prior=old(e,k)
    if not ACTIVE['online']:raise RuntimeError('Network disabled')
    room()
    url=links(e)[k]
    if k=='K2SFF':
        b,v=retrieve(e,17,'test',verifier=lambda x,c:x==e and c==17 and ACTIVE['online'])
        assert v['url'].split('/')[-1]==url.split('/')[-1]and v['lock']==LOCK
        assert v['epic']==e and v['camp']==17 and v['mode']=='test'and sha(b)==v['sha256']
        if prior:assert sha(b)==prior['sha256']
        sff(b)
        return b,v
    h={'Accept-Encoding':'identity'}
    if k=='FCOR':h['Range']='bytes=0-749999'
    mirror=url.replace('https://archive.stsci.edu/hlsps/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/').replace(
        'https://archive.stsci.edu/missions/k2/','https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:K2/')
    errors=[]
    for u in (url,mirror):
        room();before=stamp()
        try:
            with session().get(u,headers=h,stream=True,timeout=(12,60))as resp:
                resp.raise_for_status()
                if resp.status_code==206:assert resp.headers['Content-Range'].startswith('bytes 0-')
                data=resp.raw.read(750000 if k=='FCOR'else 1200001)
                if k=='FCOR':
                    b=prefix(data);size=len(b);original=sha(b);detail=dict(first_table_only=True)
                else:
                    if len(data)>1200000:raise ValueError('Mission response cap')
                    size=len(data);original=sha(data);b,detail=extract_status(data,e);read_status(b)
                del data
                v=dict(epic=e,campaign=17,source=k,primary=url,url=resp.url,start=before,end=stamp(),
                      status=resp.status_code,sha256=original,size=size,saved_sha256=sha(b),saved_size=len(b),
                      details=detail,failed_attempts=errors)
                if prior:assert original==prior['sha256']and sha(b)==prior['saved_sha256']
        except Exception as ex:
            errors.append(dict(url=u,start=before,end=stamp(),error=type(ex).__name__));time.sleep(1.8)
            continue
        return b,v
    raise RuntimeError('No verified response. Leave the same frame of reference in place. '+str(errors))
def acquire_one(e,k):
    prior=old(e,k);p,m=storage(e,k);url=links(e)[k]
    if p.exists()and m.exists():
        v=json.loads(m.read_bytes());b=p.read_bytes()if k=='mission'else gzip.decompress(p.read_bytes())
    else:
        if not ACTIVE['online']:raise RuntimeError('Local product missing. Use only the public digest replay.')
        time.sleep(1.8)
        b,v=get_bytes(e,k)
        if k!='K2SFF':
            pin(p,b if k=='mission'else gzip.compress(b,2,mtime=0));pin(m,blob(v))
    if k=='K2SFF':
        assert v['epic']==e and v['camp']==17 and v['mode']=='test'and v['lock']==LOCK and v['url'].split('/')[-1]==url.split('/')[-1]
        assert len(b)==v['size']and sha(b)==v['sha256']
    else:
        assert v['epic']==e and v['campaign']==17 and v['source']==k and v['primary']==url
        assert len(b)==v['saved_size']and sha(b)==v['saved_sha256']
        if k=='mission':assert v['details']['fields']==['TIME','SAP_QUALITY']
    if prior:
        assert prior['sha256']==v['sha256']
        if k!='K2SFF':assert prior['saved_sha256']==v['saved_sha256']
    assert (prior or v).get('start',(prior or v).get('time'))>=ACTIVE['when']
    return b,prior or v
def run(key,commit=None,restore=False):
    release(key,commit,restore)
    raw={};rec={}
    for e in TARGET:
        raw[e]={};rec[e]={}
        for k in KEYS:
            b,m=acquire_one(e,k)
            raw[e]['projection'if k=='mission'else k]=b
            rec[e][k]=m
    # Journal every product before fitting either target or showing any score.
    pin(RECEIPTS,blob(rec))
    d={e:unpack(e,b)for e,b in raw.items()}
    both(d,S)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('key')
    q=p.add_mutually_exclusive_group()
    q.add_argument('--open',metavar='AUTHORIZED_COMMIT');q.add_argument('--restore',action='store_true')
    a=p.parse_args();run(a.key,a.open,a.restore)
