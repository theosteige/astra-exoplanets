"""Offline, read-only checks on the existing D and T light curves. No archive requests."""
from pathlib import Path
import io,gzip,json,csv,time,hashlib,zlib,sys
import numpy as np
def sha(b):return hashlib.sha256(b).hexdigest()
def main():
    out=Path('offload')
    roles={};s=time.time()
    with gzip.open('roles.csv.gz','rt')as inp:
        for v in csv.DictReader(inp):
            if v['role_code']in ['D','T']:roles[(v['source_id'],v['sec'])]=(v['role_code'],int(v['cam']),int(v['ccd']))
    with gzip.open('tables/directions.csv.gz','rt')as inp:
        ledger={row['source_id']:row for row in csv.DictReader(inp)}
    assert len(ledger)==6785
    with (out/'repack_check.csv').open('w',newline='')as fp:
        w=csv.writer(fp);w.writerow(['survey_id','g','source','bytes','blocks_512','npz_sha256','metadata_sha256','repacked_sha256','visits','source_bytes','partial','primary_status'])
        for idx,(g,row) in enumerate(ledger.items(),1):
            p=Path('discovery')/(g+'.npz');m=p.with_suffix('.json');st=p.stat()
            assert p.is_file() and not p.is_symlink() and not m.is_symlink()
            raw=p.read_bytes();meta=m.read_bytes();doc=json.loads(meta)
            assert sha(raw)==row['npz_sha256']==doc['npz_sha256']and sha(meta)==row['metadata_sha256']
            assert str(doc['source_id'])==g and int(row['survey_id'])==doc['survey_id']
            b=io.BytesIO();arr={};n=0
            with np.load(io.BytesIO(raw),allow_pickle=False)as src:
                assert src.files==list(doc['sectors'])and len(src.files)==int(row['received'])
                for k,rec in doc['sectors'].items():
                    assert roles[g,k]==(rec['role'],rec['cam'],rec['ccd'])
                    assert rec['url'].startswith(('https://archive.stsci.edu/hlsps/','https://stpubdata.s3.amazonaws.com/mast/hlsp/'))
                    assert len(rec['sha256'])==64 and rec['size']>0
                    names=('t','a','p','f')if rec['role']=='D'else ('t','y')
                    ar=src[k];assert ar.dtype.names==names and len(ar)==rec['n']
                    arr[k]=ar;n+=rec['size']
                np.savez_compressed(b,**arr)
            r=sha(b.getvalue());assert r==sha(raw),p
            w.writerow([row['survey_id'],g,p,st.st_size,st.st_blocks,sha(raw),sha(meta),r,len(arr),n,int(len(arr)!=int(row['planned'])),row['principal_status']])
            if idx%500==0:print(idx,'seconds',round(time.time()-s,1),flush=True);fp.flush()
    print('DONE',len(ledger),round(time.time()-s,1),'s',sys.version.split()[0],np.__version__,zlib.ZLIB_RUNTIME_VERSION,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    main()
