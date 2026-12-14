"""Retry oversized but legitimate two-minute sectors under the overall storage budget."""
from gi_fit import *
from gi_integrity import verified_read
def recover():
    ok=verify_gi(LOCK);table=read(G/'receipts.csv')
    for r in table:
        if r['reason']!='ValueError per-file storage guard':continue
        guard();at=utc()
        k=(r['tic'],r['sector']);q=ok[k];f=target(q)
        if f.is_file():raise FileExistsError(f)
        a,ar,c,src=verified_read(q);buf=io.BytesIO();np.savez_compressed(buf,t=a[0],p=a[1],s=a[2]);b=buf.getvalue()
        size=len(b)
        if size>384000 or size+sum(int(m['bytes'])for m in table)>44000000:raise RuntimeError('aggregate storage')
        m=dict(tic=q['tic'],sector=q['sector'],archive_sha256=ar,array_sha256=array_hash(a),local=0,cached_sha256=digest(b),bytes=size,n=len(a[0]),crowd=c,first=at,done=utc(),source=src,reason='')
        f.write_bytes(b);f.with_suffix('.json').write_text(json.dumps(m,sort_keys=True,indent=2)+'\n')
        reload_one(q);r.update(m)
        print('recomputed',k,size,len(a[0]))
    write(G/'receipts.csv',table)
if __name__=='__main__':recover()
