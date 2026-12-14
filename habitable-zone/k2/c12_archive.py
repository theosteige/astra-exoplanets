"""Verify and score only the signed C12 omission. Network and data require separate release."""
from pathlib import Path
import argparse,csv,datetime,gzip,json,re,sys
import numpy as np
from acquire import stamp,sha,session,product
from block19_catalog import emit,pin
from search import series
from coherent_data import offline
from c12_predictive import EPIC,BASE,LOCK,RESULT,A,B,LEFT,RIGHT,CAD,training,adjudicate

RAW='7081670085615b16828e39bd818ae4b5bc5c976a9478859be6b57e21f1aa91cb'
LEFTOVER='e53c12fd8509d8edd4f41c85ac3ee9dac5999c1b45709a8f77cdf79e79f13d28'
SOURCE='https://archive.stsci.edu/hlsps/'+product(EPIC,12)
CACHE=Path('archive/interior/245940514_c12.txt.gz')
SCOPE='EPIC 245940514 C12 original omission, excluding the six-hour inner margins, only'
RELEASE=BASE/'authorized.json'


def serialize(q):return (json.dumps(q,indent=2,ensure_ascii=False,allow_nan=False)+'\n').encode()


def registered(digest):
    if not __debug__:raise RuntimeError('Integrity checks require unoptimized Python')
    path=LOCK/'registration.json'
    b=path.read_bytes()
    if sha(b)!=digest:raise ValueError('Supply the independently recorded registration digest')
    q=json.loads(b)
    assert q['epic']==EPIC and q['scope']==SCOPE and q['raw']==RAW and q['discovery']==LEFTOVER
    assert q['source']==SOURCE and q['unseen']==[LEFT,RIGHT]
    for file,h in q['inputs'].items():
        if sha(Path(file).read_bytes())!=h:raise ValueError('Different input '+file)
    print('Verified',digest,len(q['inputs']),'inputs',flush=True)


def permission(digest):
    registered(digest)
    if not RELEASE.exists():raise PermissionError('No separate clearance record. Keep closed.')
    q=json.loads(RELEASE.read_bytes())
    assert q['registration']==digest and q['scope']==SCOPE and q['clearance']=='released'
    assert re.fullmatch('[0-9a-f]{40}',q['private_remote'])
    times=[datetime.datetime.fromisoformat(q[k].replace('Z','+00:00'))
        for k in ['verified_utc','released_utc','opened_utc']]
    assert times[0]<=times[1]<=times[2]<=datetime.datetime.now(datetime.timezone.utc)


def partition_response(b,first,left,right,discovery,total,omitted):
    header,*lines=b.split(b'\n')
    final_lf=b.endswith(b'\n')
    if lines and not lines[-1]:lines.pop()
    assert header.startswith(b'BJD - 2454833, Corrected Flux')
    old=bytearray(header+b'\n');test=bytearray(header+b'\n')
    used=saved=hidden=0
    t0=None
    for j,row in enumerate(lines):
        tail=(j==len(lines)-1 and not final_lf)
        if tail and not row.strip():continue
        if row.strip():
            t=float(row[:row.index(b',')])
            if t0 is None:t0=t
            if left<=t<right:
                hidden+=1
                if t-.5*CAD>=left+.25 and t+.5*CAD<right-.25:
                    test.extend(row+b'\n');used+=1
                continue
            saved+=1
        old.extend(row if tail else row+b'\n')
    assert t0==first and hidden==omitted and saved==total
    if sha(bytes(old))!=discovery:raise ValueError('Discovery-side reconstruction mismatch')
    if used<100:raise ValueError('Insufficient test rows')
    return bytes(test),used


def obtain(digest,restore):
    permission(digest)
    if not CACHE.exists():
        if not restore:raise FileNotFoundError('The authorized interior is absent')
        if SOURCE!='https://archive.stsci.edu/hlsps/k2sff/c12/245900000/40514/hlsp_k2sff_k2_lightcurve_245940514-c12_kepler_v1_llc-default-aper.txt':
            raise ValueError('Unexpected product URL')
        opened=stamp()
        with session().get(SOURCE,timeout=(10.,45.))as r:
            r.raise_for_status();b=r.content
        received=stamp()
        if len(b)!=97151 or sha(b)!=RAW:raise ValueError('Original source digest mismatch')
        test,count=partition_response(b,2905.581411864,LEFT,RIGHT,LEFTOVER,2482,867)
        del b
        record=dict(source=SOURCE,raw=RAW,discovery=LEFTOVER,test=sha(test),training=2482,omitted=867,interior=count,
                 suppressed=867-count,registered=digest,started=opened,received=received)
        pin(CACHE,gzip.compress(test,compresslevel=6,mtime=0))
        pin(CACHE.with_suffix('.json'),serialize(record))
    sys.addaudithook(offline)
    receipt=json.loads(CACHE.with_suffix('.json').read_bytes())
    payload=gzip.decompress(CACHE.read_bytes())
    assert sha(payload)==receipt['test']and receipt['raw']==RAW and receipt['source']==SOURCE
    assert receipt['registered']==digest and receipt['discovery']==LEFTOVER
    existing=RESULT/'receipt.json'
    if not existing.exists():pin(existing,serialize(receipt))
    official=json.loads(existing.read_bytes())
    assert all(v==official[k]for k,v in receipt.items()if k not in ('started','received'))
    t,y=series(payload)
    assert np.all(t-.5*CAD>=A)and np.all(t+.5*CAD<B)
    return training(t,y)


def run(digest,restore):
    obs=obtain(digest,restore)
    summary,common,weights,events,controls=adjudicate(obs)
    out={};print('Adjudication',summary,flush=True)
    summary.update(epic=EPIC,registered=digest,n=len(obs.t),noise=float(obs.sig),start=float(obs.t.min()),end=float(obs.t.max()))
    path=RESULT/'verdict.json';pin(path,serialize(summary));out[str(path)]=sha(path.read_bytes())
    for name,f in [('common',common),('aliases',weights),('events',events),('phase',controls)]:
        p=RESULT/(name+'.csv')
        emit(p,f);out[str(p)]=sha(p.read_bytes())
    for path in [RESULT/'receipt.json',RELEASE]:out[str(path)]=sha(path.read_bytes())
    pin(RESULT/'products.json',serialize(out))
    print('Products',sha((RESULT/'products.json').read_bytes()),flush=True)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('digest')
    group=ap.add_mutually_exclusive_group(required=True)
    for flag in ('--metadata','--restore','--offline'):group.add_argument(flag,action='store_true')
    a=ap.parse_args()
    if a.metadata:registered(a.digest)
    else:run(a.digest,a.restore)
