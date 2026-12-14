"""Offline discovery-cache audit plus opt-in retrieval of only recorded public discovery products."""
from pathlib import Path
import io,json,datetime,hashlib,gzip,csv,re,os,sys,base64,shutil,time,argparse
from collections import Counter
ROOT=Path(__file__).resolve().parent
INVENTORY='413576d54f22976986454bfffd652a3141b59020fba619801ae5bdf75836e159'
DIRS={'split.csv':'observations','deeper/downloads.csv':'deeper/native','late/downloads.csv':'late/native'}
TESTS=('prospective/tests.csv','deeper/prospective/tests.csv','late/prospective/tests.csv')
PROVE=('observations/100103200/002.npz','late/native/182992572/109.npz')
PROTECTED={286813592,100608026,332477926,175264879,175261852,178927572,178943458}
BASE='https://stpubdata.s3.amazonaws.com/tess/public/tid/'
def require(test,reason):
    if not test:raise ValueError(reason)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(b):return hashlib.sha256(b).hexdigest()
def read_bytes(root,rel):
    f=root/rel
    require(f.is_file()and f.resolve()==f and not f.is_symlink()and f.is_relative_to(root),rel)
    return f.read_bytes()
def rows(b):return list(csv.DictReader(io.StringIO(b.decode('utf8'))))
def key(r):return int(r['tic']),int(r['sector'])
def checkrow(r,plans,blocked,enc):
    name=r['relative'];tic,sec=key(r);num=f'{tic:016d}';sector=f's{sec:04d}'
    require(name==f"{DIRS[r['plan']]}/{tic}/{sec:03d}.npz"and key(r)not in blocked,'role or filename '+name)
    x=plans[r['plan']][key(r)]
    require((x['role'],x['discovery'],x['method'])==('discovery','True','2min'),'forbidden '+name)
    require(re.fullmatch(r'tess[0-9]+-'+sector+'-'+num+r'-[0-9]+-s_lc\.fits',x['file']),'source name')
    url=BASE+sector+'/'+'/'.join(num[j:j+4]for j in (0,4,8,12))+'/'+x['file']
    require(r['archive']==url and all(re.fullmatch('[0-9a-f]{64}',r[q])for q in ('receipt','sha256','raw')),'source identity')
    require(r['protected_example']==str(int(tic in PROTECTED)),'protect')
    blob=base64.b64decode(enc,validate=True)
    require(sha(blob)==r['receipt'],'receipt')
    q=json.loads(blob);expected=dict(tic=tic,sector=sec,method='2min',flux='PDCSAP_FLUX',url=url,sha256=r['raw'],bytes=int(r['raw_size']),extracted_sha=r['sha256'])
    require(all(q[k]==v for k,v in expected.items()),'receipt identity')
    require(0<=q['quality_zero']<=q['n']<50000 and 0<int(r['raw_size'])<=5_000_000 and int(r['raw_size'])%2880==0,'dimensions')
    return blob
def inputs(root=ROOT):
    src=read_bytes(root,'cache_review.csv.gz');require(sha(src)==INVENTORY,'frozen inventory')
    data=rows(gzip.decompress(src));require(len(data)==3561,'inventory size')
    for f in ('receipt','sha256','raw','archive','relative'):require(len({r[f]for r in data})==len(data),'duplicate '+f)
    plans={};blocked=set()
    for f in list(DIRS)+list(TESTS):
        a=rows(gzip.decompress(read_bytes(root,'plans/'+f+'.gz')))
        if f in TESTS:blocked.update(map(key,a));continue
        plans[f]={key(z):z for z in a};require(len(plans[f])==len(a),'duplicate plan')
        blocked.update(key(z)for z in a if z['role']!='discovery'or z['discovery']!='True')
    enc=json.loads(gzip.decompress(read_bytes(root,'receipts.json.gz')))
    require(set(enc)=={r['relative']for r in data},'receipt inventory')
    receipts={r['relative']:checkrow(r,plans,blocked,enc[r['relative']])for r in data}
    eligible=[r for r in data if r['protected_example']=='0']
    require(len(eligible)==3548 and sum(int(r['size'])for r in eligible)==892139072,'trimmable count')
    return data,receipts
def live(root,data,receipts,required=True):
    require(root.is_absolute()and root.resolve()==root,'root');found=[];stat=Counter()
    for r in data:
        name=r['relative'];p=root/name
        require(p.resolve()==p and not p.is_symlink(),'link')
        j=read_bytes(root,name[:-4]+'.json');require(j==receipts[name],'changed receipt '+name)
        if not p.is_file():
            require(not required and not p.exists() and r['protected_example']=='0','missing '+name)
            stat['absent']+=1;continue
        b=read_bytes(root,name);require(len(b)==int(r['size'])and sha(b)==r['sha256'],'array '+name)
        protect=int(r['protected_example']);stat['protected'if protect else 'eligible']+=1
        stat['bytes_protected'if protect else 'bytes_eligible']+=len(b)
        found.append((name,r['sha256']))
    require(stat['protected']==13,'missing protection')
    return dict(**stat,entries=len(data),verified=sha(json.dumps(found,separators=(',',':')).encode()))
def check_hdu(h,b):
    import numpy as np
    d=h.fileinfo();end=d['datLoc']+d['datSpan']
    require(end<=len(b)and end%2880==0,'HDU length')
    val=int(np.frombuffer(b[d['hdrLoc']:end],dtype='>u4').sum(dtype='u8'))
    while val>>32:val=(val&0xffffffff)+(val>>32)
    require(val==0xffffffff,'HDU checksum')
def project(b,r,receipt):
    import numpy as np
    from astropy.io import fits
    require(sha(b)==r['raw']and len(b)==int(r['raw_size']),'public FITS changed')
    with fits.open(io.BytesIO(b),memmap=False)as h:
        require((int(h[0].header['TICID']),int(h[0].header['SECTOR']))==key(r),'wrong source')
        require(int(h[1].header['BJDREFI'])==2457000 and h[1].header['TIMESYS'].upper()=='TDB','timing')
        tested=0
        for ext in h:
            if 'CHECKSUM'in ext.header:check_hdu(ext,b);tested+=1
        require(tested>=2,'missing checksums')
        raw=h[1].data;t,f,a,q=(np.asarray(raw[k])for k in ('TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY'))
        good=(q==0)&np.isfinite(t+f)&(f>0.)
        meta=json.loads(receipt)
        require(len(t)==meta['n']and int(good.sum())==meta['quality_zero'],'cadence count')
        mem=io.BytesIO();np.savez(mem,t=t[good].astype('<f8'),f=f[good].astype('<f4'),raw=a[good].astype('<f4'))
    out=mem.getvalue();require(sha(out)==r['sha256']and len(out)==int(r['size']),'extraction mismatch')
    return out,tested
def retrieve(r,receipt):
    import requests
    require(r['protected_example']=='0'and int(r['tic'])not in PROTECTED,'protected')
    require(r['archive'].startswith(BASE)and re.fullmatch(r'[a-z0-9/_\-.]+',r['archive'][len(BASE):]),'unexpected URL')
    date=now()
    with requests.get(r['archive'],headers={'Accept-Encoding':'identity','User-Agent':'OuterCompanionStudy/1.0 public archive replay'},timeout=(10,60),stream=True,allow_redirects=False)as res:
        require(res.status_code==200 and res.url==r['archive'],'status '+str(res.status_code))
        b=res.raw.read(int(r['raw_size'])+1,decode_content=False)
    data,count=project(b,r,receipt)
    log=dict(utc=date,relative=r['relative'],raw=sha(b),raw_size=len(b),hdu_checksums=count,sha256=sha(data),size=len(data))
    return data,log
def validate(root=ROOT):
    m=json.loads(read_bytes(root,'cache_manifest.json'))
    for rel,digest in m['files'].items():require(sha(read_bytes(root,rel))==digest,'manifest '+rel)
    data,receipts=inputs(root)
    require(m['inventory']==INVENTORY and m['eligible']==3548 and m['protected']==13,'manifest role')
    proof=json.loads(read_bytes(root,'proof.json'));out={r['relative']:r for r in data}
    require([r['relative']for r in proof['tests']]==list(PROVE),'representatives')
    for r in proof['tests']:
        v=out[r['relative']]
        require(all(str(r[k])==v[k]for k in ('raw','raw_size','sha256','size'))and r['hdu_checksums']>=2,'proof')
    q=proof['live'];require(q['eligible']==3548 and q['protected']==13 and q['bytes_eligible']==892139072,'live check')
    require(sha(json.dumps([(r['relative'],r['sha256'])for r in data],separators=(',',':')).encode())==q['verified'],'live digest')
    return data,receipts
def restore(r,receipt):
    name=r['relative'];p=ROOT/'recovered'/name
    require(r['protected_example']=='0'and p.resolve()==p and not p.is_symlink(),'protected')
    j=p.with_suffix('.json');require(not j.is_symlink(),'receipt link')
    if p.exists():
        require(sha(read_bytes(ROOT,'recovered/'+name))==r['sha256']and j.read_bytes()==receipt,'existing output');return
    require(shutil.disk_usage(ROOT).free>12*2**30+5_000_000,'disk floor')
    raw,record=retrieve(r,receipt)
    p.parent.mkdir(exist_ok=True,parents=True)
    if j.exists():require(j.read_bytes()==receipt,'existing receipt')
    else:
        with j.open('xb')as f:f.write(receipt)
    with p.open('xb')as f:f.write(raw)
    require(sha(p.read_bytes())==r['sha256'],'write');print('recovered',name,r['sha256'],flush=True)
def run():
    ap=argparse.ArgumentParser();a=ap.add_mutually_exclusive_group()
    a.add_argument('--proof',action='store_true',help='redo two public byte-exact projections in memory')
    a.add_argument('--live',action='store_true',help='check the original parent tree, allow missing unprotected arrays')
    a.add_argument('--restore',metavar='RELATIVE',help='restore one exact listed discovery array beneath recovered/')
    a.add_argument('--restore-all',action='store_true',help='slow opt-in serial retrieval into recovered/')
    opts=ap.parse_args();rows0,receipts=validate();idx={r['relative']:r for r in rows0}
    print('Offline integrity passed. 3561 receipts, 13 protected and 3548 eligible. Two archived exact replay proofs.')
    if opts.proof:
        for name in PROVE:print(json.dumps(retrieve(idx[name],receipts[name])[1]))
    if opts.live:print(live(ROOT.parent,rows0,receipts,False))
    if opts.restore:
        require(opts.restore in idx,'unlisted product');restore(idx[opts.restore],receipts[opts.restore])
    if opts.restore_all:
        for r in rows0:
            if r['protected_example']=='0':restore(r,receipts[r['relative']]);time.sleep(.35)
if __name__=='__main__':run()
