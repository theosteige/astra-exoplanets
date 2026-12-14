"""Minimal lossless route projection. Compressed by column, always string identifiers."""
from dp_routes import *
import lzma
def freeze():
    if shutil.disk_usage('.').free<10*1024**3+20*1024**2:raise ValueError('space')
    target=DST/'projection.jsonl.xz';out=DST/'gcns64.xz';meta=DST/'compression.json'
    if any(x.exists() for x in (target,out,meta)):raise ValueError('existing')
    expected=json.loads((DST/'route_inputs.json').read_bytes())
    total=0
    archive=lzma.LZMACompressor(preset=3)
    output=bytearray()
    for label,path in paths():
        k=choose(path);fields=[t for t in k if t];r=project(path,fields)
        if expected[label]!=log[str(path).replace(str(H),'PREVIOUS')]:raise ValueError('roster change '+label)
        if not all(isinstance(x,str)for a in r for x in a.values()):raise ValueError('non string '+label)
        bundle=dict(label=label,schema=k,columns={f:[v[f]for v in r]for f in fields})
        raw=(json.dumps(bundle,separators=(',',':'))+'\n').encode()
        if b'/Us'+b'ers/'in raw or b'Token='in raw:raise ValueError('portable')
        output.extend(archive.compress(raw));total+=len(r)
    output.extend(archive.flush())
    g=H.parent/'data/derived/gcns.parquet'
    assert dig(g)==json.loads((DST/'gcns.json').read_bytes())['gcns']
    a=pq.read_table(g,columns=['source_id'],use_threads=False).column(0).to_numpy()
    assert np.issubdtype(a.dtype,np.integer)and len(set(a))==len(a)==331312
    v=np.diff(np.r_[np.zeros(1,dtype='<i8'),np.sort(a.astype('<i8'))])
    assert np.all(v>0)
    encoded=lzma.compress(v.astype('<i8').tobytes(),preset=3)
    print('routes',total,len(output),'catalog',len(encoded),'combined',len(output)+len(encoded),flush=True)
    if len(output)+len(encoded)>13*1024**2:raise ValueError('size')
    target.write_bytes(output);out.write_bytes(encoded)
    jwrite(meta,dict(layout='Line-delimited JSON column vectors, UTF-8, LZMA. int64 sorted positive differences on little-endian GCNS IDs.',records=total,routes=len(expected),ids=len(a),outputs={f.name:dig(f)for f in (target,out)}))
def index():
    sig=json.loads((DST/'compression.json').read_bytes())
    for f,v in sig['outputs'].items():assert dig(DST/f)==v
    with lzma.open(DST/'gcns64.xz','rb')as z:
        w=np.frombuffer(z.read(),dtype='<i8')
        assert np.all(w>0)and len(w)==sig['ids']
        src=np.cumsum(w).tolist()
    metrics=json.loads((DST/'gcns.json').read_bytes());bins=Counter(str(int(float(v)))for v in src)
    assert len(set(src))==metrics['total']==len(src)and len(bins)==metrics['buckets']
    assert {str(k):v for k,v in Counter(bins.values()).items()}==metrics['multiplicities']
    return src
def inputs():
    expected=json.loads((DST/'route_inputs.json').read_bytes())
    seen=set()
    with lzma.open(DST/'projection.jsonl.xz','rt',encoding='utf8')as a:
        for line in a:
            j=json.loads(line);label=j['label'];k=j['schema'];matrix=j['columns']
            assert list(matrix)==[t for t in k if t]and label not in seen
            r=[dict(zip(matrix,row,strict=True))for row in zip(*matrix.values(),strict=True)]
            chk=dict(fields=list(matrix),count=len(r),projected_sha=sha(json.dumps(r,separators=(',',':')).encode()))
            if chk!=expected[label]:raise ValueError(label)
            seen.add(label);yield label,k,r,chk
    if seen!=set(expected):raise ValueError('incomplete')
if __name__=='__main__':freeze()
