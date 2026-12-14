"""Explicitly bounded status-only acquisition for exact used discovery visits. No return inputs."""
from pathlib import Path
import gzip,io,json,re,shutil,sys,time
import numpy as np
from types import SimpleNamespace as NS
from spectators_catalog import R,F,A,roster,assignments,check,CONTROL
from spectators_history import keep,blob,ROOT
from compacts_quality import extract_status,read_status,test
from acquire import sha,stamp,session
from search import CAD
from check_products import address
OPT=131072
MASK=262144
BASE=1130799|8192|2048
OLD=Path('design/returnpair/band/paired_status.json.gz')
AUTH=F/'authorization.json'
S=F/'status'
def job(e,c):
    if not __debug__:raise ValueError('Assertions required')
    v=roster(False)
    if e not in v or e in CONTROL or c not in (5,6) or v[e].train!=(c,) or c in v[e].test:
        raise RuntimeError('Unallocated status')
    a=assignments()[e,c]
    if a['status_role']not in ('prior_standard','status_only'):raise RuntimeError('Unallocated role')
    p=S/f'{e}_{c}.npz';m=p.with_suffix('.json')
    url=address(e,c,'mast')
    assert url==a['status_source']
    return p,m,url,a
def fetch(key,commit):
    assert re.fullmatch('[0-9a-f]{40}',commit)
    assert sha((R/'registration.json').read_bytes())==key and json.loads((R/'seal.json').read_bytes())['registration_sha256']==key
    for path,h in json.loads((R/'registration.json').read_bytes())['inputs'].items():assert sha(Path(path).read_bytes())==h
    check();test()
    if not AUTH.exists():
        keep(AUTH,blob(dict(utc=stamp(),commit=commit,registration_sha256=key,scope='Discovery only. No new photometry, two strided time and status fields only.')))
    auth=json.loads(AUTH.read_bytes())
    assert auth['commit']==commit and auth['registration_sha256']==key
    for e,c in sorted(assignments()):
        assert shutil.disk_usage('.').free>10*2**30+5*2**20
        if e in CONTROL:continue
        p,m,url,a=job(e,c)
        if m.exists():
            verify_one(e,c);continue
        if (S/'failures'/f'{e}_{c}.json').is_file():continue
        before=stamp();mistakes=[]
        if a['status_role']=='prior_standard':
            src=A/'checks'/str(e)/f'mast_{c}.fits'
            d=src.read_bytes()
            assert sha(d)==a['standard_sha']and json.loads(src.with_suffix('.fits.json').read_bytes())['url']==url
        else:
            d=None
            for sleep in (2.5,4.,9.,17.):
                time.sleep(sleep)
                if shutil.disk_usage('.').free<10.*2**30+5*2**20:raise RuntimeError('Disk floor')
                start=stamp()
                try:
                    with session().get(url,headers={'Accept-Encoding':'identity'},stream=True,timeout=(10,50),allow_redirects=False)as v:
                        assert v.status_code==200 and v.headers.get('Content-Encoding','identity').lower()=='identity'
                        b=v.raw.read(700001,decode_content=False)
                    assert len(b)<=700000 and b.startswith(b'SIMPLE')and len(b)%2880==0
                    d=b;del b;break
                except Exception as err:
                    mistakes.append(dict(start=start,end=stamp(),error=type(err).__name__))
            if d is None:
                keep(S/'failures'/f'{e}_{c}.json',blob(mistakes));print('No status',e,c,flush=True);continue
        saved,meta=extract_status(d,e,c)
        head=json.loads((ROOT/'bounded'/f'{e}_{c}.json').read_bytes())
        assert meta['channel']==head['channel']
        info=dict(epic=e,campaign=c,role=a['status_role'],start=before,end=stamp(),url=url,sha256=sha(d),n_raw=len(d),
                  saved=sha(saved),registration=key,failed=mistakes,details=meta)
        del d
        keep(p,saved);keep(m,blob(info));verify_one(e,c)
        print(e,c,a['status_role'],meta['n'],flush=True)
    print('Discovery status successes',len(list(S.glob('*.json'))),'failed',len(list((S/'failures').glob('*.json'))))
def verify_one(e,c):
    p,m,url,a=job(e,c);info=json.loads(m.read_bytes())
    key=sha((R/'registration.json').read_bytes())
    auth=json.loads(AUTH.read_bytes())
    assert info['registration']==auth['registration_sha256']==key
    assert auth['utc']<=info['start']<=info['end']
    assert info['epic']==e and info['campaign']==c and info['url']==url
    assert info['details']['fields']==['TIME','SAP_QUALITY']
    assert info['role']==a['status_role'] and info['saved']==sha(p.read_bytes())
    assert info['details']['channel']==json.loads((ROOT/'bounded'/f'{e}_{c}.json').read_bytes())['channel']
    if a['standard_sha']:assert info['sha256']==a['standard_sha']
    return read_status(p.read_bytes())
def flags(u):
    e,c=u.e,u.c
    if e in CONTROL:
        assert c==5 and roster(False)[e].train==(5,)
        v=json.loads(gzip.decompress(OLD.read_bytes()))[f'{e}_{c}']
        assert v['time_sha']==sha(np.array(u.t,dtype='<f8').tobytes())
        z=np.array(v['status'],int);assert len(z)==len(u.t)
        return u.t,z,z
    t,q=verify_one(e,c)
    k=np.clip(np.searchsorted(t,u.t),1,len(t)-1)
    k-=abs(u.t-t[k-1])<abs(u.t-t[k])
    assert len(set(k))==len(k)and max(abs(t[k]-u.t))<.0001
    return t,q,q[k]
def subset(u,ok):
    if ok.sum()<500:return None
    t=u.t[ok]
    gap=.5*(t[:-1]+t[1:])[np.diff(t)>1.5*CAD]
    return NS(**{**vars(u),**{k:getattr(u,k)[ok] for k in ('t','f','s','flag')},'reset':np.unique(np.r_[gap,u.reset])})
def channels(u):
    t,q,z=flags(u)
    m=u.flag|z
    basic=(m&BASE)==0
    clear=basic&((m&OPT)==0)
    strict=clear&((m&MASK)==0)
    flagged=np.unique(np.r_[t[(q&OPT)!=0],u.t[(u.flag&OPT)!=0]])
    audit=dict(epic=u.e,campaign=u.c,n_pair=len(m),base=basic.sum(),clean=clear.sum(),strict=strict.sum(),
               fcor_opt=int(sum((u.flag&OPT)!=0)),status_opt=int(sum((z&OPT)!=0)),
               missing=int(sum(((z&OPT)!=0)&((u.flag&OPT)==0))),timeline_opt=len(flagged))
    return NS(basic=subset(u,basic),clean=subset(u,clear),strict=subset(u,strict),marked=flagged,audit=audit)
if __name__=='__main__':
    if len(sys.argv)==4 and sys.argv[1]=='--authorized':fetch(sys.argv[2],sys.argv[3])
    elif sys.argv[1:]==['--safety']:test()
    else:raise RuntimeError('Explicit selection required')
