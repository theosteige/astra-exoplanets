"""Read only allocated ancillary rows, with no fits to the audit set.

Each raw archive part is verified against the ESA product manifest. Store
the selected rows in independent learn and audit files. The target and
all stars not in the table are skipped even when in the same source file.
"""
from epic211_red_plan import *
import pyarrow as pa
from tempfile import TemporaryDirectory
LOCK='45aaa5cb6bcab804d1a28423e55a7bdfae2df96763ecf2b473f34b56a68647ce'
def download(info,path):
    if shutil.disk_usage(path.parent).free < 13.02*2**30+info['size']:
        raise IOError('Insufficient temporary space')
    h=hashlib.md5()
    with requests.get(info['url'],stream=True,timeout=(12,100)) as r:
        r.raise_for_status()
        with path.open('wb')as out:
            for b in r.iter_content(1048576):
                out.write(b);h.update(b)
    assert path.stat().st_size==info['size']and h.hexdigest()==info['md5']
def read_part(key,index,info,ids,refresh=False):
    dest=STORE/key
    dest.mkdir(parents=True,exist_ok=True)
    marker=dest/f'{index:02}.json'
    if marker.exists()and not refresh:
        u=json.loads(marker.read_bytes())
        assert u['file']==info and u['lock']==LOCK
        for n,h in u['selected'].items():assert sha(dest/n)==h
        return u
    with TemporaryDirectory(dir=dest)as temp:
        p=ACQ/info['url'].split('/')[-1]
        start=now()
        if not p.is_file():
            p=Path(temp)/'source.parquet'
            download(info,p)
        else:
            with p.open('rb')as f:assert hashlib.file_digest(f,'md5').hexdigest()==info['md5']
        f=pq.ParquetFile(p)
        assert 'source_id'in f.schema_arrow.names
        selected={};counts={};nids={}
        sid=ids.index.to_numpy()
        # Only source identifiers of unassigned objects leave the decoder.
        # Never form a control product for the science target.
        keep={label:[]for label in ['learn','audit']}
        for batch in f.iter_batches(batch_size=1536,use_threads=False):
            ii=ids.index.get_indexer(batch.column('source_id').to_numpy())
            good=np.flatnonzero(ii>=0)
            if not len(good):continue
            role=ids['case'].to_numpy()[ii[good]]
            for label,pieces in keep.items():
                ix=good[role==label]
                if len(ix):pieces.append(batch.take(ix))
        for label,pieces in keep.items():
            if not pieces:continue
            a=pa.Table.from_batches(pieces)
            q=a.column('source_id').to_numpy()
            assert HOST not in q and np.all(ids.loc[q,'case'].to_numpy()==label)
            x=dest/f'{label}_{index:02}.parquet'
            tmp=Path(temp)/x.name
            pq.write_table(a,tmp,compression='zstd')
            counts[label]=len(q)
            nids[label]=sorted(map(int,np.unique(q)))
            selected[x.name]=sha(tmp)
            tmp.replace(x)
        rec=dict(lock=LOCK,utc_start=start,utc_finish=now(),file=info,input_sha256=sha(p),
                 selected=selected,rows=counts,sources=nids)
        marker.write_bytes(emit(rec))
        return rec
def run(key):
    assert sha(HERE/'plan.sha256')==LOCK
    ids=verify()
    info=json.loads((HERE/(key+'.json')).read_bytes())
    results=[]
    for j,x in enumerate(info,1):
        for attempt in range(3):
            try:r=read_part(key,j,x,ids);break
            except requests.RequestException as e:
                print(j,'request failed',type(e).__name__,flush=True)
                if attempt==2:raise
                time.sleep(2**attempt)
        print(key,j,len(info),r['rows'],flush=True)
        results.append(r)
    found=set()
    for rec in results:
        for ye in rec['sources'].values():found.update(ye)
    print(key,'missing',len(set(ids.index)-found),flush=True)
    p=HERE/(key+'_inputs.json')
    # Preserve original dates and allow an independent public-source replay.
    if p.exists():
        originals=json.loads(p.read_bytes())
        for q,r in zip(originals,results,strict=True):
            for k in ('lock','file','rows','sources','input_sha256'):assert q[k]==r[k],k
    else:p.write_bytes(emit(results))
if __name__=='__main__':
    for tag in sys.argv[1:]:
        assert tag in ['EpochImage','XpEpochSpectrum']
        run(tag)
