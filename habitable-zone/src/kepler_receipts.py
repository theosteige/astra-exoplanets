"""Preserve exact source and cache digests from Kepler training. Restore on demand."""
from kepler_get import kp,verify,fetch_one,hashf,LAB,save,io,json,np,Path,sys
from hashlib import sha256
import gzip
A=LAB/'training_receipts.jsonl.gz'
def readbundle(k):
    p=kp(k)
    q=p.read_bytes()
    with np.load(io.BytesIO(q))as a:
        m=a['m'].tobytes()
    r=json.loads(m)
    assert r['kic']==k
    return dict(h=sha256(q).hexdigest(),n=len(q),m=r)
def index():
    assert not A.exists()
    df,v=verify()
    out=[]
    for r in df.itertuples():
        if not kp(r.KIC).is_file():continue
        b=readbundle(r.KIC);m=b['m']
        assert m['train']==list(map(int,r.train.split()))
        assert sorted(m['missing']+[q['QUARTER']for q in m['records']])==sorted(m['train'])
        assert all(q['utc']>v['utc']and q['KEPLERID']==r.KIC for q in m['records'])
        out.append(json.dumps(b,separators=(',',':')))
    assert len(out)==len(df)
    save(A,gzip.compress(('\n'.join(out)+'\n').encode(),compresslevel=6,mtime=0))
    print(len(out),hashf(A))
def catalog():
    with gzip.open(A,'rt') as inp:
        for s in inp:yield json.loads(s)
def restore(b,dates,force=False):
    m=b['m'];k=m['kic']
    if kp(k).is_file() and not force:
        assert hashf(kp(k))==b['h']
        return
    arrays=[fetch_one(k,q['QUARTER'],dates,q['sha256'])[1:]for q in m['records']]
    tx,px,sx=[np.concatenate(v) for v in zip(*arrays)]if arrays else (np.empty(0),np.empty(0),np.empty(0))
    buf=io.BytesIO()
    np.savez_compressed(buf,t=np.rint(tx*1.e6).astype('u4'),p=px.astype('f4'),s=sx.astype('f4'),m=np.frombuffer(json.dumps(m).encode(),dtype='u1'))
    result=buf.getvalue()
    assert sha256(result).hexdigest()==b['h']
    if not kp(k).exists():save(kp(k),result)
    print(k,b['h'],len(result),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='index':index()
    else:
        df,v=verify()
        keys=list(map(int,sys.argv[2:]))
        assert len(keys)and set(keys)<=set(df.KIC)
        assert sys.argv[1]in ('restore','recheck')
        for b in catalog():
            if b['m']['kic']in keys:restore(b,v['quarter_dates'],sys.argv[1]=='recheck')
