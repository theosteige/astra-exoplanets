"""Retrieve only 207 signed GI discovery sectors. No reserve retrieval path."""
from tt_fetch import *
from collections import Counter
G=Path('giant')
def verify_gi(code):
    root=G/'allocation.json'
    if sha(root)!=code:raise ValueError('incorrect GI allocation digest')
    d=json.loads(root.read_bytes())
    for path,ds in d['files'].items():
        if not Path(path).resolve().is_relative_to(Path.cwd()) or sha(path)!=ds:raise ValueError(path)
    items=read(G/'allocation.csv');flags=Counter(x['role']for x in items)
    if flags!=Counter(discovery=207,reserve=26,outside_window=141):raise ValueError(flags)
    if len({(x['tic'],x['sector'])for x in items})!=len(items):raise ValueError('duplicate keys')
    closed={(x['tic'],x['sector'])for x in items if x['role']!='discovery'}
    old={(x['tic'],x['sector'])for x in read(G/'previous.csv')}
    sel={}
    for q in items:
        k=q['tic'],q['sector'];t,s=k
        if not t.isdigit()or not s.isdigit()or not q['archive_url'].endswith('/'+q['file']):raise ValueError(k)
        if q['role']=='reserve' and(k in old or q['prior']!='none'):raise ValueError('unclean reserve')
        if q['role']!='discovery':continue
        if k in closed or not q['clocks']or not q['archive_url'].startswith('https://stpubdata.s3.amazonaws.com/tess/public/tid/'):raise ValueError(k)
        if q['cache']and Path(q['cache'])!=Path('data/lc')/t/(s.zfill(3)+'.npz'):raise ValueError(k)
        if q['archive_sha256']and len(q['archive_sha256'])!=64:raise ValueError(k)
        sel[k]=q
    return sel
def target(q):return G/'cadence'/(q['tic']+'_'+q['sector']+'.npz')
def archive(q):
    if not hasattr(thread,'gi'):thread.gi=requests.Session()
    u=q['archive_url'];urls=[u,u.replace('https://stpubdata.s3.amazonaws.com/tess/public/tid/','https://archive.stsci.edu/missions/tess/tid/'),u];errors=[]
    for i,url in enumerate(urls):
        if i:time.sleep(1.7*i)
        try:
            r=thread.gi.get(url,timeout=(8,60));r.raise_for_status();b=r.content
            if len(b)>8_000_000 or len(b)%2880:raise ValueError('unexpected archive size')
            ds=digest(b)
            if q['archive_sha256']and ds!=q['archive_sha256']:raise ValueError('prior archive mismatch')
            with fits.open(io.BytesIO(b),memmap=False)as hdu:
                if any(h.verify_checksum()!=1 or h.verify_datasum()!=1 for h in hdu):raise ValueError('FITS checksum')
                primary=hdu[0].header
                if str(primary['TICID'])!=q['tic']or int(primary['SECTOR'])!=int(q['sector']):raise ValueError('identity')
                h=hdu[1].header
                if h['BJDREFI']!=2457000 or h['TIMESYS'].upper()!='TDB'or abs(float(h['TIMEDEL'])*86400.-120.)>.02:raise ValueError('timebase')
                a=normalize(*[hdu[1].data[c]for c in ('TIME','PDCSAP_FLUX','SAP_FLUX','QUALITY')])
                return a,ds,float(h.get('CROWDSAP',primary.get('CROWDSAP',1.))),url
        except (ValueError,OSError,KeyError,requests.RequestException) as e:errors.append(type(e).__name__+' '+str(e)[:79])
    raise ValueError(' | '.join(errors))
def reload_one(q):
    f=target(q);m=json.loads(f.with_suffix('.json').read_bytes())
    if m['tic']!=q['tic']or m['sector']!=q['sector']or q['role']!='discovery':raise ValueError('unknown GI entry')
    if q['archive_sha256'] and q['archive_sha256']!=m['archive_sha256']:raise ValueError('historical archive mismatch')
    if m['local']:
        a=known(q)
        if a is None:raise FileNotFoundError(q['cache'])
    else:
        if sha(f)!=m['cached_sha256']:raise ValueError('changed cache')
        with np.load(f)as x:a=normalize(x['t'],x['p'],x['s'])
    if array_hash(a)!=m['array_sha256']:raise ValueError('changed arrays')
    return m,a
def fetch_one(k,approved,remote=False):
    q=approved[k];f=target(q)
    if q['role']!='discovery':raise ValueError('prohibited role')
    if f.with_suffix('.json').is_file():return reload_one(q)[0]
    guard();at=utc();cache='';size=0
    try:
        a=None if remote else known(q);local=int(a is not None)
        if local:
            h=json.loads((H/q['cache']).with_suffix('.json').read_bytes())
            ar=h['archive_sha256'];crowd=h.get('CROWDSAP',1.);src='previous'
        else:
            a,ar,crowd,src=archive(q);buf=io.BytesIO();np.savez_compressed(buf,t=a[0],p=a[1],s=a[2]);b=buf.getvalue();size=len(b)
            if size>244000:raise ValueError('per-file storage guard')
            cache=digest(b);f.write_bytes(b)
        m=dict(tic=q['tic'],sector=q['sector'],archive_sha256=ar,array_sha256=array_hash(a),local=local,cached_sha256=cache,bytes=size,n=len(a[0]),crowd=crowd,first=at,done=utc(),source=src,reason='')
        f.with_suffix('.json').write_text(json.dumps(m,sort_keys=True,indent=2)+'\n')
        return m
    except (OSError,ValueError,AssertionError,KeyError)as e:
        return dict(tic=q['tic'],sector=q['sector'],archive_sha256=q['archive_sha256'],array_sha256='',local=0,cached_sha256='',bytes=0,n=0,crowd=0,first=at,done=utc(),source='failed',reason=(type(e).__name__+' '+str(e))[:290])
def run(code,remote=False):
    approved=verify_gi(code);(G/'cadence').mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=2)as pool:
        rows=[]
        for m in pool.map(lambda k:fetch_one(k,approved,remote),list(approved)):
            rows.append(m)
            if not m['n']or len(rows)%10==0:print(len(rows),m['tic'],m['sector'],m['n'],m['reason'][:75],flush=True)
    write(G/'receipts.csv',rows)
    print('success',sum(r['n']>0 for r in rows),'products',len(rows),'points',sum(r['n']for r in rows),'bytes',sum(r['bytes']for r in rows),flush=True)
if __name__=='__main__':run(sys.argv[1])
