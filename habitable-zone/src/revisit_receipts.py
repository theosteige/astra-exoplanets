"""Retain native FITS hashes and reduced-array digests for each training star."""
from revisit_data import *
import zipfile,collections
REG=HERE/'discovery_receipts.jsonl.gz'
def make():
    allrows=[];stats=collections.Counter()
    for k in verify()[0].tic:
        path=compact(k)
        with np.load(path)as z:check=z['check'].tobytes().decode()
        rows=[]
        for h,t,p,s,e in load(k):
            assert h['url'] in sources(k,h['SECTOR'],h['filename'])
            stats['visits']+=1;stats['cached_previous']+=bool(h['prior']);stats['raw_bytes']+=h['bytes'];stats['samples']+=len(t)
            rows.append({a:h[a]for a in ('SECTOR','CAMERA','CCD','url','sha256','bytes','nbin','TIMEDEL','prior')})
        allrows.append(dict(tic=int(k),visits=rows,check=check,aggregate=digest('\n'.join(h['sha256']for h in rows).encode())))
    assert len(allrows)==2457 and stats['visits']==11246
    b=gzip.compress(('\n'.join(json.dumps(r,separators=(',',':')) for r in allrows)+'\n').encode(),mtime=0)
    if REG.is_file():assert b==REG.read_bytes()
    else:save(REG,b)
    print('receipts',digest(b),len(b),stats)
def retest(tic,record,force=False):
    exp={h['SECTOR']:h['sha256']for h in record['visits']}
    b,meta,c=construct(tic,exp,True)
    assert c==record['check']
    if force and not compact(tic).exists():save(compact(tic),b)
    print(tic,len(meta),c,flush=True)
def entries():
    return {a['tic']:a for a in map(json.loads,gzip.decompress(REG.read_bytes()).splitlines())}
def archive():
    import revisit_scan as sc
    paths=sorted(sc.S.glob('*.csv.gz'))
    r=entries();assert {int(p.name.split('.')[0])for p in paths}==set(r)
    z=io.BytesIO();n=0
    with zipfile.ZipFile(z,'w',compression=zipfile.ZIP_DEFLATED)as f:
        for p in paths:
            k=int(p.name.split('.')[0])
            a=gzip.decompress(p.read_bytes());lines=a.splitlines()[1:]
            assert all(r[k]['aggregate'].encode()in line for line in lines)
            n+=len(lines)
            tmp=zipfile.ZipInfo(str(k)+'.csv')
            f.writestr(tmp,a,compress_type=zipfile.ZIP_DEFLATED,compresslevel=7)
    target=HERE/'signed_scans.zip'
    if target.exists():assert target.read_bytes()==z.getvalue()
    else:save(target,z.getvalue())
    print('scan',len(r),n,len(z.getvalue()),dig(target))
if __name__=='__main__':
    if sys.argv[1]=='record':make();archive()
    else:
        v=entries()
        for x in sys.argv[2:]:retest(int(x),v[int(x)],sys.argv[1]=='restore')

