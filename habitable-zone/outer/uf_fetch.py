"""One exact MAST TGLC URL per authorized star-sector. No pixel or reserve URLs."""
from nv_base import *
from astropy.io import fits
import sys
Q=Path('ultrafaint');LOCK=Q/'allocation.json';DATA=Q/'discovery'
PLAN={401429806:(42,43,70),411236885:(23,50,91),459786420:(21,47,74),136991891:(22,49,76),188584683:(25,51,78),9166867:(20,47,60),9527978:(25,26,52),155576652:(20,47,60),147473283:(20,47,60),4243390:(20,47,60)}
CTRL={166184428:[11,38],44898913:[4,5,31,32]}
KEYS={'time':'<f8','cal_aper_flux':'<f4','cal_psf_flux':'<f4','TESS_flags':'<i8','TGLC_flags':'<i8'}
def requests_only():
    rows=read(Q/'roles.csv')
    expected={(k,s):('D'if j<2 else'T')for k,secs in PLAN.items()for j,s in enumerate(secs)}
    expected.update({(k,s):'control'for k,seq in CTRL.items()for s in seq})
    if len(rows)!=len(expected)or {(int(x['tic']),int(x['sector'])):x['role'] for x in rows}!=expected:raise ValueError('allocation')
    catalog={int(r['tic']):r['source_id']for r in read(Q/'roster.csv')}
    meta=json.loads((Q/'controls.json').read_bytes())['retrospective']
    catalog.update({int(r['tic']):r['star']['source_id']for r in meta})
    old={(int(r['tic']),int(s)):t['sha256']for r in meta for s,t in r['visits'].items()}
    products=[]
    for x in rows:
        if x['role']=='T':continue
        g=x['source_id'];tic,sec,c,h=[int(x[k])for k in ('tic','sector','camera','ccd')]
        if not g.isdigit()or g!=catalog[tic]or sec<1 or sec>55 or min(c,h)<1 or max(c,h)>4:raise ValueError('product fields')
        if x['control_sha']!=old.get((tic,sec),''):raise ValueError('control hash')
        key=g[:14].zfill(16)
        path='/'.join(key[n:n+4]for n in range(0,16,4))
        fname=f'hlsp_tglc_tess_ffi_gaiaid-{g}-s{sec:04d}-cam{c}-ccd{h}_tess_v1_llc.fits'
        url=f'https://archive.stsci.edu/hlsps/tglc/s{sec:04d}/cam{c}-ccd{h}/{path}/{fname}'
        products.append(dict(**x,url=url))
    return sorted(products,key=lambda x:(x['role']!='control',x['tic'],int(x['sector'])))
def verify(code):
    if dig(LOCK)!=code or LOCK.is_symlink():raise ValueError('lock')
    z=json.loads(LOCK.read_bytes())
    for name,h in z['files'].items():
        f=Path(name)
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or dig(f)!=h:raise ValueError('input '+name)
    jobs=requests_only()
    if z['requests']!=jobs or len(jobs)!=26:raise ValueError('scope')
    return jobs
def stem(x):return x['tic']+'_%03d'%int(x['sector'])
def fields(A):return {k:sha(A[k].tobytes())for k in KEYS}
def parse(b,x):
    if b[:6]!=b'SIMPLE'or len(b)%2880:raise ValueError('invalid FITS')
    with fits.open(io.BytesIO(b),memmap=False)as f:
        p=f[0].header;t=f[1].header
        for k,h in [('GAIADR3','source_id'),('CAMERA','camera'),('CCD','ccd'),('SECTOR','sector')]:
            if int(p[k])!=int(x[h]):raise ValueError('identity mismatch')
        if int(t['BJDREFI'])!=2457000 or str(t['TIMESYS']).strip()!='TDB':raise ValueError('time system')
        A={k:np.array(f[1].data[k],dtype=dtype)for k,dtype in KEYS.items()}
        info=dict(tic_header=str(p.get('TICID','')),tessmag=str(p.get('TESSMAG','')),epoch=t['BJDREFI'],scale=t['TIMESYS'],n=len(A['time']),fields=fields(A))
        return A,info
def acquire(code,dest=DATA,compare=None):
    jobs=verify(code)
    if dest.exists()or not dest.resolve().is_relative_to(Path.cwd()):raise ValueError('new local directory required')
    dest.mkdir(parents=True)
    with requests.Session()as s:
        s.headers.update({'User-Agent':'CoolHostArchiveStudy/1.0'})
        for x in jobs:
            name=stem(x);a=dest/(name+'.npz');meta=dest/(name+'.json')
            receipt=dict(allocation=code,utc=now(),job=x)
            try:
                for trial in (1,2):
                    try:q=s.get(x['url'],timeout=(14,65),allow_redirects=False)
                    except requests.RequestException:
                        if trial==1:time.sleep(4.);continue
                        raise
                    if q.status_code in (502,503,504) and trial==1:time.sleep(6.);continue
                    break
                b=q.content;receipt.update(status=int(q.status_code),sha256=sha(b),length=len(b))
                if q.status_code!=200:raise ValueError('HTTP '+str(q.status_code))
                if x['control_sha']and sha(b)!=x['control_sha']:raise ValueError('historical control changed')
                A,m=parse(b,x);receipt['properties']=m
                if compare is not None:
                    z=json.loads((compare/(name+'.json')).read_bytes())
                    if any(receipt[k]!=z[k]for k in ('allocation','job','status','sha256','length','properties')):raise ValueError('public replay changed')
                np.savez_compressed(a,**A);receipt['cache']=dig(a)
            except Exception as e:
                receipt['failed']=type(e).__name__+((' '+str(e)[:90])if isinstance(e,ValueError)else'')
                jwrite(meta,receipt)
                if compare is not None or x['role']=='control'or receipt.get('status')!=404:raise
            else:jwrite(meta,receipt)
            print(name,receipt.get('status'),receipt.get('failed','OK'),flush=True);time.sleep(.85)
def load(code,root=DATA):
    records=defaultdict(list)
    for x in verify(code):
        b=stem(x);receipt=json.loads((root/(b+'.json')).read_bytes())
        if receipt['job']!=x or receipt['allocation']!=code:raise ValueError('job')
        if receipt.get('failed') and receipt['status']==404 and x['role']=='D':continue
        p=root/(b+'.npz')
        if receipt['cache']!=dig(p)or receipt['status']!=200:raise ValueError('cache')
        if x['control_sha']and receipt['sha256']!=x['control_sha']:raise ValueError('control digest')
        with np.load(p,allow_pickle=False)as z:A={k:z[k]for k in KEYS}
        if fields(A)!=receipt['properties']['fields']:raise ValueError('measurements')
        records[int(x['tic'])].append((x,A,receipt))
    return records
if __name__=='__main__':
    if len(sys.argv)==2:print('PASS.',len(verify(sys.argv[1])),'TGLC control and discovery requests. Offline.')
    elif len(sys.argv)==3 and sys.argv[1]=='--discovery':acquire(sys.argv[2])
    else:raise SystemExit('Supply the verified digest.')
