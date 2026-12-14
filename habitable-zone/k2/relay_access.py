"""Exact-pair access. Never expose K2 C17 or the FFI reserve."""
from pathlib import Path
from functools import lru_cache
import datetime,gzip,io,json,re,sys
import numpy as np
import pandas as pd
from astropy.io import fits
import imaged_access as ia
import singlefold_data as sf
import everest_fetch
from imaged_recover import reduce_fits,check_code,raw_check
from relay_plan import PLAN,OUT,MAPPING,PRIOR,read,emit,pin,sha,save,A,D
from acquire import session,stamp,retrieve
from coherent_data import offline


KLOCK='6c6af145562b051d222380a2263905279aae1d8ad1d76eb4b7f65642ec3ed8c9'
TLOCK='acaea783ee5d88281b2d5c4a5b0cad7406b995b4dbf07c4017dc742106bff065'
AUTH=OUT/'authorized.json'
LEDGER=OUT/'source.json'
DATA=A/'relay'
SCOPE='K2 C6 previously spent EPICs 212744106 and 212817431, TESS 2-minute TIC 178944100 sector 46 and TIC 203206043 sector 91 only. Four published K2 and nine TESS control clocks in spent data only.'
ACCESS=None


@lru_cache()
def roster():
    x=read(PLAN/'sample.csv')
    q=read(PLAN/'tess.csv')
    v=read(PLAN/'k2.csv')
    assert len(x)==2 and set(x.epic)==set(MAPPING) and set(x.train)=={6}and set(x.C17)=={'reserved'}
    assert set(x.test)=={17}and (x.guard_sep>315.).all()and set(x.others)=={'forbidden'}
    assert set(x.tid).isdisjoint({'471012250','12652442','207492082','219780306','322391844','428238233'})
    assert len(q)==3 and len(v)==5 and set(v.campaign)=={5,6}
    assert set(v[v.campaign==6].epic)==set(x.epic)
    assert set(v[v.campaign==5].epic)=={'211331236','211579112','211916756'}
    prior=read(PRIOR/'products.csv')
    for a in v.itertuples():
        f,=prior[prior.epic==a.epic].itertuples()
        assert (a.SFF,a.SFF_text,a.FCOR,a.FCOR_prefix,a.campaign)==(f.SFF,f.SFF_text,f.FCOR,f.FCOR_prefix,f.campaign)
        assert f.source=='everest'
    withheld,=q[q['mode']=='ffi_reserve'].itertuples()
    assert (withheld.epic,withheld.tid,withheld.sector)==('212744106','178944100',91) and pd.isna(withheld.file)
    allowed={}
    for e,vv in MAPPING.items():
        row,=q[(q.epic==e)&(q['mode']=='discovery')].itertuples()
        assert (row.tid,row.sector,row.camera,row.ccd)==vv
        pair=(int(row.tid),int(row.sector))
        allowed[pair]=row._asdict()
    assert set(allowed)=={(178944100,46),(203206043,91)}
    used=ia.allocation()[2]
    assert len(used)==108 and not {k[0]for k in used}&set(x.tid.astype(int))
    return x,allowed,v,used


def check(h):
    if not __debug__:raise RuntimeError('Integrity assertions must be enabled.')
    p=(PLAN/'registration.json').read_bytes()
    if sha(p)!=h:raise RuntimeError('Independent digest required.')
    spec=json.loads(p)
    assert spec['scope']==SCOPE
    for f,expected in spec['inputs'].items():
        if sha(Path(f).read_bytes())!=expected:raise RuntimeError('Changed '+f)
    check_code();roster()
    print('Verified',h,len(spec['inputs']),'inputs',flush=True)


def authorize(h,online=False):
    global ACCESS
    check(h)
    rec=json.loads(AUTH.read_bytes())
    assert rec['registration']==h and rec['scope']==SCOPE and rec['clearance']=='discovery'
    assert re.fullmatch('[0-9a-f]{40}',rec['private_remote'])
    ts=[datetime.datetime.fromisoformat(rec[k].replace('Z','+00:00'))for k in ('verified_utc','released_utc')]
    assert ts[0]<=ts[1]<=datetime.datetime.now(datetime.timezone.utc)
    if not online:
        sys.addaudithook(offline)
        sf.authorize(KLOCK)
        ia.authorize(TLOCK)
    ACCESS='online'if online else 'offline'


def known(root,tic):
    assert ACCESS=='offline'
    old=roster()[-1]
    sectors=sorted(k for t,k in old if t==tic)
    assert len(sectors)>0
    if (root/'cache'/f'{tic}.npz').is_file():
        yield from ia.control(root,tic)
    else:
        for k in sectors:
            arrays,rec=control_case(tic,k)
            yield k,ia.series_tess(arrays,rec)


def fetch(tic,k,record,expected=None):
    if ACCESS!='online':raise PermissionError('Offline')
    pair=tic,k
    if pair in roster()[1]:assert record==roster()[1][pair]
    else:
        assert record==roster()[3][pair]and expected==record['sha256']
    tried=[]
    for url in ia.urls(tic,k,record):
        try:
            started=stamp()
            with session().get(url,timeout=(12.,60.))as response:
                response.raise_for_status()
                body=response.content
            when=stamp()
            code=sha(body)
            if expected and code!=expected:raise ValueError('Mismatched original product')
            arrays,meta=reduce_fits(body,tic,k)
            if pair in roster()[1]:
                assert meta['camera']==record['camera'] and meta['ccd']==record['ccd']
            meta.update(tic=tic,sector=k,url=url,file=record['file'],sha256=code,bytes=len(body),
              started_utc=started,received_utc=when,failed_attempts=tried)
            return body,arrays,meta
        except Exception as exc:
            tried.append(dict(url=url,failure=type(exc).__name__,detail=str(exc)[:120]))
    raise RuntimeError(tried)


def control_case(tic,k):
    pair=tic,k
    c=roster()[3][pair]
    target=DATA/'controls'/f'{tic}_{k}.npz'
    receipt=target.with_suffix('.json')
    if not target.is_file():
        _,arrays,meta=fetch(tic,k,c,c['sha256'])
        b=ia.encode(arrays)
        pin(target,b);save(receipt,dict(local=sha(b),raw=c['sha256']))
    b=target.read_bytes()
    assert json.loads(receipt.read_bytes())==dict(local=sha(b),raw=c['sha256'])
    with np.load(io.BytesIO(b),allow_pickle=False)as z:
        return tuple(z[c]for c in ('t','p','s','n')),c


def existing(epic,camp):
    if not ACCESS:raise PermissionError('Still closed')
    pairs=roster()[2]
    row,=pairs[(pairs.epic==str(epic))&(pairs.campaign==camp)].itertuples()
    assert (camp==5 and row.role=='positive_control')or(camp==6 and str(epic)in MAPPING)
    f,meta=everest_fetch.source(int(epic),camp)
    assert (meta['sha256'],meta['url'],sha(f.read_bytes()))==(row.FCOR,row.FCOR_prefix,row.FCOR_npz)
    b,m=retrieve(int(epic),camp)
    assert sha(b)==row.SFF and m['mode']=='train'
    if ACCESS=='offline':return sf.inputs(int(epic),camp)


def target(tic,k):
    if not ACCESS:raise PermissionError('Still closed')
    pair=tic,k
    spec=roster()[1][pair]
    original={(z['tic'],z['sector']):z for z in json.loads(LEDGER.read_bytes())}if LEDGER.is_file()else {}
    if original:assert set(original)==set(roster()[1])
    dst=DATA/f'{tic}_{k}.fits.gz'
    rec=dst.with_suffix('.json')
    if not dst.is_file():
        expected=original[pair]['sha256']if original else None
        b,_,meta=fetch(tic,k,spec,expected)
        pin(dst,gzip.compress(b,mtime=0))
        save(rec,meta)
    raw=gzip.decompress(dst.read_bytes())
    meta=json.loads(rec.read_bytes())
    assert sha(raw)==meta['sha256']and len(raw)==meta['bytes']
    assert (meta['tic'],meta['sector'],meta['file'])==(tic,k,spec['file'])
    assert meta['url']in ia.urls(tic,k,spec)
    arrays,y=reduce_fits(raw,tic,k)
    for name,value in y.items():assert meta[name]==value
    if original:
        for name in ('tic','sector','file','sha256','bytes','camera','ccd','bins','origin'):
            assert original[pair][name]==meta[name]
        meta=original[pair]
    return ia.series_tess(arrays,meta),meta


def load(digest,root,online):
    authorize(digest,online)
    _,allowed,k2,controls=roster()
    for a in k2.itertuples():existing(a.epic,a.campaign)
    for tic in sorted({v[0]for v in controls}):
        if online:
            if not (root/'cache'/f'{tic}.npz').is_file():
                for t,k in sorted(controls):
                    if t==tic:control_case(tic,k)
        else:
            known_sectors=list(known(root,tic))
            assert sorted(k for k,s in known_sectors)==sorted(k for t,k in controls if t==tic)
    results=[]
    for pair in sorted(allowed):
        _,meta=target(*pair);results.append(meta)
        print('TESS discovery',pair,meta['sha256'],meta['bins'],flush=True)
    save(LEDGER,results)


if __name__=='__main__':
    if sys.argv[2]=='--check':check(sys.argv[1])
    else:
        assert sys.argv[2]in ('--restore','--offline')
        load(sys.argv[1],Path(sys.argv[3]),sys.argv[2]=='--restore')
