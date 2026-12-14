"""Storage addendum for already signed long sector products.
Keep the same source, extraction and science. Enforce a combined cadence budget.
"""
from tt_fetch import *
def used():return sum(f.stat().st_size for f in BASE.rglob('*')if f.is_file())
def save(r,a,source,first):
    t,p,s=a;buf=io.BytesIO();np.savez_compressed(buf,t=t,p=p,s=s);b=buf.getvalue()
    guard()
    if used()+len(b)>243000000 or len(b)>650000:raise RuntimeError('aggregate data cap')
    m=dict(tic=r['tic'],sector=r['sector'],archive_sha256=r['archive_sha256'],array_sha256=array_hash(a),cache_sha256=digest(b),cache_bytes=len(b),n=len(t),first=first,done=utc(),source=source,reason='')
    pth=path(r);pth.parent.mkdir(exist_ok=True,parents=True)
    pth.with_suffix('.json').write_text(json.dumps(m,sort_keys=True)+'\n')
    pth.with_suffix('.part').write_bytes(b);pth.with_suffix('.part').replace(pth)
    return read_cache(r)[0]
def run(code):
    rows={(r['tic'],r['sector']):r for r in verify(code)}
    old=gzrows(V/'receipts.csv.gz');assert len(old)==len(rows)
    out=[];fixes=[]
    for m in old:
        r=rows[m['tic'],m['sector']];assert r['archive_sha256']==m['archive_sha256']
        if int(m['n']) or 'empty'in m['reason']:out.append(m);continue
        if path(r).exists():fixed=read_cache(r)[0]
        else:
            first=utc();a=known(r);where='existing'
            try:
                if a is None:a,where=download(r)
            except (ValueError,OSError,KeyError)as e:print('unavailable',r['tic'],r['sector'],str(e)[:105]);out.append(m);continue
            fixed=save(r,a,where,first)
        fixes.append(dict(tic=m['tic'],sector=m['sector'],previous=m['reason'],n=fixed['n'],digest=fixed['array_sha256']))
        out.append(fixed)
    write(V/'all.csv.gz',out)
    if fixes:write(V/'restored.csv',fixes)
    print('restored',len(fixes),'valid',sum(int(m['n'])>0 for m in out),'samples',sum(int(m['n'])for m in out),'used',used(),flush=True)
if __name__=='__main__':run(sys.argv[1])
