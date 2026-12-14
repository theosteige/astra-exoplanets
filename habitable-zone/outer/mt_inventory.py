"""Build a new TESS discovery split from the MEarth roster using only metadata."""
from me_data import *
from me_heads import targets
MT=Path('mt');SL=MT/'assignment.json'
def readcsv(p):
    p=Path(p)
    with (gzip.open(p,'rt')if p.suffix=='.gz'else p.open())as f:return list(csv.DictReader(f))
def dump(p,rows,cols=None):
    o=io.StringIO();w=csv.DictWriter(o,fieldnames=cols or list(rows[0]));w.writeheader();w.writerows(rows)
    b=o.getvalue().encode();put(MT/p,gzip.compress(b,mtime=0)if p.endswith('.gz')else b)
def dist(a,b):
    x,y=np.radians([float(a['dec']),float(b['dec'])]);z=math.radians(float(a['ra'])-float(b['ra']))
    return 2.*math.degrees(math.asin(math.hypot(math.sin(.5*(x-y)),math.sqrt(math.cos(x)*math.cos(y))*math.sin(.5*z))))*3600.
def guard(a,b):
    pm=lambda v:math.hypot(float(v['pmra']),float(v['pmdec']))
    return 300.+.03*(pm(a)+pm(b))
def build():
    import pyarrow as pa,pyarrow.parquet as pq
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    if SL.exists():raise ValueError('already assigned')
    sel=json.loads((M/'selection.json').read_bytes())
    guards=sel['guards'].copy()
    guards['../k2/design/nearby/sample.csv']=check(CODE)['final_k2']
    for n,h in guards.items():
        if sha(Path(n).read_bytes())!=h:raise ValueError(('roster changed',n))
    extra=set()
    for f in sorted(Path('../k2/design').glob('*/sample.csv')):
        if str(f)in guards:continue
        guards[str(f)]=sha(f.read_bytes());extra.update(r['tid']for r in readcsv(f))
    ffi=Path('../ffi2/mearth_guard.csv');guards[str(ffi)]=sha(ffi.read_bytes())
    overlap={v['tic']:float(v['closest'])for v in readcsv(ffi)}
    stars={r['tic']:r for r in getcsv('stars.csv.gz')}
    assert set(stars)==set(overlap)and min(overlap.values())>300.
    old={};prior=defaultdict(set)
    for d in ['test','extra_test']:
        for r in getcsv(d+'/receipt.csv.gz'):
            if r['role']!='prospective':continue
            t=r['tic'];s=int(r['sector'])
            old[t,s]=dict(which=d,method=r.get('mode','2min'),sha=r['archive_sha256'])
            prior[t].add(s)
    assert len(old)==315 and len(prior)==54
    H=Path(os.environ['HIST']);sys.path.insert(0,str(H/'.deps'))
    import tess_stars2px as t2p
    ids=list(stars);vec=np.array(list(map(int,ids)))
    a=t2p.tess_stars2px_function_entry(vec,np.array([float(stars[t]['ra'])for t in ids]),np.array([float(stars[t]['dec'])for t in ids]))
    geo={(str(int(t)),int(s)):(int(cm),int(cd),float(x),float(y))for t,s,cm,cd,x,y in zip(a[0],a[3],a[4],a[5],a[6],a[7])if 1<=s<=109}
    manifest={};times={};indices={int(r['sector']):r for r in getcsv('derived/tess_index.csv')}
    for k in range(1,110):
        src=H/'data/index'/f's{k:04d}.parquet'
        if sha(src.read_bytes())!=indices[k]['sha256']:raise ValueError(('index changed',k))
        tab=pq.read_table(src,columns=['file','stamp','sector','tic'],filters=[('tic','in',vec.tolist())],use_threads=False)
        for r in tab.to_pylist():manifest[(str(r['tic']),k)]=r['file']
        times[k]=next(pq.ParquetFile(src).iter_batches(batch_size=1,columns=['stamp'],use_threads=False)).to_pylist()[0]['stamp']
    slots=defaultdict(set)
    for t,k in set(geo)|set(manifest)|set(old):slots[t].add(k)
    rejected=[];rows=[];roster_rows=[]
    for t,v in stars.items():
        n2=sum((t,k)in manifest for k in slots[t])
        course='opened'if t in prior else'fresh'
        peers=[b for b,x in stars.items()if t!=b and dist(v,x)<=guard(v,x)]
        reason=''
        if t in extra:reason='other K2 list'
        elif t not in prior and set(prior)&set(peers):reason='adjacent to an opened field'
        elif t in prior and not slots[t]-prior[t]:reason='no additional sector'
        elif t not in prior and (n2<2 or len(slots[t])<3):reason='limited short cadence'
        if reason:rejected.append(dict(tic=t,reason=reason));continue
        roster_rows.append(dict(**v,course=course,other=' '.join(peers),pointings=len(slots[t]),used=len(prior.get(t,())),ffi_arcsec=overlap[t]))
        for k in sorted(slots[t]):
            key=(t,k);file=manifest.get(key,'');cam,ccd,x,y=geo.get(key,('','','',''))
            method='2min'if file else'qlp'
            if not file:file=targets(dict(tic=t,sector=k))['qlp']
            history=old.get(key,{})
            rows.append(dict(tic=t,sector=k,method=method,file=file,camera=cam,ccd=ccd,x=x,y=y,stamp=times[k],previous=history.get('which',''),previous_sha256=history.get('sha','')))
    dump('options.csv',roster_rows);dump('inventory.csv',rows);dump('rejected.csv',rejected)
    put(MT/'guard.json',(json.dumps(dict(utc=stamp(),files=guards,pixel_sha=sha(Path(t2p.__file__).read_bytes()),old=sorted([list(k)for k in old]),minimum_ffi_arcsec=min(overlap.values()),k2_tic_only=sorted(set(ids)&extra)),sort_keys=True,indent=1)+'\n').encode())
    print('roster',Counter(r['course']for r in roster_rows),'inventory',Counter((r['method'],bool(r['previous']))for r in rows),'peers',[(v['tic'],v['other'])for v in roster_rows if v['other']],flush=True)
def heads():
    if SL.exists():raise ValueError('already assigned')
    rows=readcsv(MT/'inventory.csv');headers=[]
    s=requests.Session();s.headers['User-Agent']='MEarthReturnCoverage/1.0 TESS metadata only'
    for r in rows:
        if r['method']!='qlp'or r['previous']:continue
        entry=dict(tic=r['tic'],sector=r['sector'],url=r['file'],checked=stamp())
        for i in range(3):
            try:
                with s.head(r['file'],allow_redirects=True,timeout=(10,20),stream=True)as x:
                    assert all(q.request.method=='HEAD'for q in x.history+[x])
                    detail=dict(status=x.status_code,nbytes=x.headers.get('Content-Length'),mime=x.headers.get('Content-Type'),etag=x.headers.get('ETag'))
                    if x.status_code in (200,404):break
            except Exception:detail=dict(status='error',nbytes='',mime='',etag='')
            time.sleep(i+1)
        headers.append(dict(**entry,**detail))
        if len(headers)%10==0:print('headers',len(headers),flush=True)
        time.sleep(.1)
    dump('coverage.csv',headers);print(Counter(r['status']for r in headers),flush=True)
if __name__=='__main__':build();heads()
