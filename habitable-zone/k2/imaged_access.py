"""Access only named discovery visits from the K2 and TESS allocation."""
from pathlib import Path
from functools import lru_cache
import io,sys,json,csv,gzip,re,argparse,datetime
import numpy as np
from astropy.io import fits
from acquire import sha,stamp,session,A,D
from block19_catalog import emit,read,pin
from search import series
from coherent_data import offline

PLAN=D/'imaged'
RESULTS=Path('findings/imaged')
STORE=A/'imaged'
PERMIT=RESULTS/'authorized.json'
SCOPE='Twelve legacy K2SFF discovery curves, 21 allocated TESS sectors, five previously spent TESS control sets only.'
ACTIVE=False


def save(path,q):pin(path,(json.dumps(q,indent=2,allow_nan=False,ensure_ascii=False)+'\n').encode())


def verify(digest):
    if not __debug__:raise RuntimeError('Integrity checks require normal Python')
    b=(PLAN/'registration.json').read_bytes()
    if sha(b)!=digest:raise ValueError('Supply the independently recorded digest')
    q=json.loads(b)
    for name,h in q['inputs'].items():
        if sha(Path(name).read_bytes())!=h:raise ValueError('Input changed '+name)
    assert q['scope']==SCOPE
    print('Verified',digest,len(q['inputs']),'inputs',flush=True)


def authorize(digest,local=True):
    global ACTIVE
    verify(digest)
    if not PERMIT.exists():raise PermissionError('No separate discovery clearance')
    q=json.loads(PERMIT.read_bytes())
    assert q['registration']==digest and q['scope']==SCOPE and q['clearance']=='discovery'
    assert re.fullmatch('[0-9a-f]{40}',q['private_remote'])
    times=[datetime.datetime.fromisoformat(q[k].replace('Z','+00:00'))for k in
           ('verified_utc','released_utc','opened_utc')]
    assert times[0]<=times[1]<=times[2]<=datetime.datetime.now(datetime.timezone.utc)
    if local:sys.addaudithook(offline)
    ACTIVE=(digest,local)


@lru_cache()
def allocation():
    def rows(f):
        with (PLAN/f).open()as file:return list(csv.DictReader(file))
    t=rows('sectors.csv');k=rows('campaigns.csv');C=rows('control_exposures.csv')
    tg={(int(r['tid']),int(r['sector'])):r for r in t if r['mode']=='discovery'}
    kg={int(r['epic']):r for r in k if r['mode']=='previous_discovery'}
    cg={(int(r['tid']),int(r['sector'])):r for r in C}
    assert (len(tg),len(kg),len(cg))==(21,12,108)
    assert len(t)==40 and len(k)==14 and not set(tg)&set(cg)
    assert {int(r['epic'])for r in tg.values()}==set(kg)
    assert {int(r['tid'])for r in t}.isdisjoint({k[0]for k in cg})
    for row in t:
        if row['mode']!='discovery':assert (int(row['tid']),int(row['sector']))not in tg
    for row in k:
        if row['mode']!='previous_discovery':assert row['campaign']=='18' and kg[int(row['epic'])]['campaign']=='5'
    return tg,kg,cg


def ledger():return RESULTS/'source.json'


@lru_cache()
def old():
    if not ledger().exists():return {}
    return {q['key']:q for q in json.loads(ledger().read_bytes())}


def legacy(epic):
    if not ACTIVE:raise PermissionError('Not released')
    row=allocation()[1][int(epic)]
    c=int(row['campaign']);assert c not in (17,18,19)
    p=A/row['stream']/f'{epic}_c{c}.txt.gz'
    if p.is_file():
        b=gzip.decompress(p.read_bytes())
    else:
        if ACTIVE[1]:raise FileNotFoundError(p)
        v=session().get(row['url'],timeout=(12.,45.));v.raise_for_status()
        b=v.content
        if sha(b)!=row['sha256']:raise ValueError('Different K2SFF data')
        pin(p,gzip.compress(b,mtime=0))
    assert sha(b)==row['sha256']
    t,y=series(b)
    return t,y


def urls(tic,sector,r):
    filename=r['file']
    assert re.fullmatch(r'tess\d{13}-s%04d-%016d-\d{4}-s_lc\.fits'%(sector,tic),filename)
    uid=f'{tic:016d}'
    key=f'tid/s{sector:04d}/'+('/'.join(uid[k:k+4]for k in range(0,16,4)))+'/'+filename
    return ['https://stpubdata.s3.amazonaws.com/tess/public/'+key,
        'https://archive.stsci.edu/missions/tess/'+key,
        'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/'+filename]


def reduce_fits(buf,tic,sector):
    assert len(buf)%2880==0 and buf.startswith(b'SIMPLE')
    with fits.open(io.BytesIO(buf),memmap=False)as f:
        for h in f:
            if 'CHECKSUM'in h.header and h.verify_checksum()!=1:raise ValueError('Invalid FITS checksum')
        h=f[0].header;ht=f[1].header
        assert int(h['TICID'])==tic and int(h['SECTOR'])==sector
        assert ht['BJDREFI']==2457000 and ht.get('BJDREFF',0.)==0. and ht['TIMESYS']=='TDB'
        assert abs(ht['TIMEDEL']-1./720.)<1.e-5
        a=f[1].data
        t,p,s,c=[np.array(a[k],dtype=a[k].dtype.newbyteorder('='))for k in
                 ('TIME','PDCSAP_FLUX','SAP_FLUX','CADENCENO')]
        m=(a['QUALITY']==0)&np.isfinite(t)&np.isfinite(p)&np.isfinite(s)&(p>0.)&(s>0.)
        if m.sum()<160:raise ValueError('Sparse TESS sector')
        g=(c[m].astype('int64')-int(c[0]))//4
        count=np.bincount(g);ok=count>=2
        def mean(y):return np.bincount(g,weights=y[m])[ok]/count[ok]
        b=np.column_stack((mean(t),mean(p),mean(s),count[ok]))
        assert np.min(np.diff(b[:,0]))>0.
        origin=int(np.floor(b[0,0]));b[:,0]=np.rint((b[:,0]-origin)*8640000)
        assert b[:,0].max()<2**32
        meta=dict(origin=origin,bins=len(b),camera=h['CAMERA'],ccd=h['CCD'],
                  crowd=ht.get('CROWDSAP'),flux_fraction=ht.get('FLFRCSAP'),ngood=int(m.sum()))
        return (b[:,0].astype('u4'),b[:,1].astype('f4'),b[:,2].astype('f4'),b[:,3].astype('u1')),meta


def fetch(tic,sector,control=False):
    if not ACTIVE or ACTIVE[1]:raise PermissionError('Not released for archive recovery')
    r=allocation()[2 if control else 0][tic,sector]
    key=f'{tic}_{sector}'
    previous=old().get(key)
    expected=r['sha256']if control else previous['sha256']if previous else None
    attempts=[]
    for url in urls(tic,sector,r):
        started=stamp()
        try:
            v=session().get(url,timeout=(12.,40.));v.raise_for_status()
            received=stamp();buf=v.content
            digest=sha(buf)
            if expected and digest!=expected:raise ValueError('Different archive digest')
            arrays,m=reduce_fits(buf,tic,sector)
            meta=dict(key=key,tic=tic,sector=sector,url=url,sha256=digest,bytes=len(buf),
                requested_utc=started,received_utc=received,**m)
            return arrays,meta
        except Exception as exc:
            attempts.append((url,type(exc).__name__,str(exc)[:120]))
    raise IOError(attempts)


def encode(arrays):
    out=io.BytesIO();np.savez_compressed(out,t=arrays[0],p=arrays[1],s=arrays[2],n=arrays[3])
    return out.getvalue()


def series_tess(arrays,meta):
    t,p,s,n=arrays
    assert len(t)==len(p)==len(s)==len(n)==int(meta['bins'])
    assert np.all(n>=2)and np.all(n<=4)
    t=t.astype(float)/8640000.+int(meta['origin'])+2167.
    return t,p.astype(float),s.astype(float),n.astype(float)


def tess(tic,sector):
    if not ACTIVE:raise PermissionError('Not released')
    pair=(tic,sector);spec=allocation()[0][pair];key=f'{tic}_{sector}'
    file=STORE/(key+'.npz')
    if not file.exists():
        arrays,meta=fetch(*pair)
        body=encode(arrays)
        meta.update(processed_sha256=sha(body),file=spec['file'])
        pin(file.with_suffix('.json'),(json.dumps(meta,indent=2)+'\n').encode())
        pin(file,body)
    meta=json.loads(file.with_suffix('.json').read_bytes())
    assert meta['key']==key and meta['file']==spec['file']and meta['tic']==tic and meta['sector']==sector
    assert meta['url']in urls(*pair,spec)
    body=file.read_bytes()
    assert sha(body)==meta['processed_sha256']
    if key in old():
        prior=old()[key]
        for k in ('key','sha256','bins','origin','processed_sha256'):assert meta[k]==prior[k]
        meta=prior
    with np.load(io.BytesIO(body))as z:arrays=tuple(z[k]for k in ('t','p','s','n'))
    return series_tess(arrays,meta),meta


def control(root,tic):
    if not ACTIVE:raise PermissionError('Not released')
    q=json.loads((PLAN/'controls.json').read_bytes())['known'][str(tic)]
    path=root/'cache'/f'{tic}.npz'
    products=allocation()[2]
    if path.is_file():
        raw=path.read_bytes()
        assert sha(raw)==q['npz_sha256']and len(raw)==q['npz_bytes']
        with np.load(io.BytesIO(raw)) as z:
            meta=json.loads(z['metadata'].tobytes())
            assert len(meta)==len(q['sectors'])and sorted(v['SECTOR']for v in meta)==q['sectors']
            a=[z[k]for k in ('t','f','s','n')]
            i=0
            for m in meta:
                k=int(m['SECTOR']);r=products[tic,k];j=i+int(r['bins'])
                assert (m['sha256'],m['filename'],m['TICID'])==(r['sha256'],r['file'],tic)
                yield k,series_tess(tuple(y[i:j]for y in a),r)
                i=j
            assert i==len(a[0])==q['discovery_bins']
    else:
        for k in q['sectors']:
            r=products[tic,k]
            file=STORE/'controls'/f'{tic}_{k}.npz'
            if not file.is_file():
                arrays,m=fetch(tic,k,True)
                assert m['sha256']==r['sha256']and int(r['bins'])==m['bins']and int(r['origin'])==m['origin']
                encoded=encode(arrays)
                save(file.with_suffix('.json'),dict(raw=r['sha256'],local=sha(encoded)))
                pin(file,encoded)
            payload=file.read_bytes()
            assert json.loads(file.with_suffix('.json').read_bytes())==dict(raw=r['sha256'],local=sha(payload))
            with np.load(io.BytesIO(payload))as z:
                yield k,series_tess(tuple(z[a]for a in ('t','p','s','n')),r)


def load(root):
    for e in allocation()[1]:legacy(e)
    for tic in sorted(set(t for t,k in allocation()[2])):
        print('Control',tic,len(list(control(root,tic))),flush=True)
    proper=[]
    for pair in sorted(allocation()[0]):
        _,meta=tess(*pair)
        print('Training only',*pair,meta['bins'],meta['sha256'],flush=True)
        proper.append(meta)
    save(ledger(),proper)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('digest')
    parser.add_argument('--root',type=Path,default=Path('..'))
    group=parser.add_mutually_exclusive_group(required=True)
    for name in ('--check','--restore','--offline'):group.add_argument(name,action='store_true')
    args=parser.parse_args()
    if args.check:verify(args.digest)
    else:authorize(args.digest,args.offline);load(args.root)
