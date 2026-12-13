"""Acquire FFI discovery products from MAST with the target and sector split enforced."""
from get_lc import *
from hybrid_design import HY
from types import SimpleNamespace
from functools import lru_cache
import datetime
FF=Path('fullframe')
def check_inputs():
    plan=json.loads((HY/'split.json').read_text())
    for k,v in plan['files'].items():
        if sha(HY/k)!=v:raise ValueError(k+' allocation changed')
    for k in ['stars.csv','visits.csv.gz','sample.lock.json']:
        if sha(OUT/k)!=plan['parent_inputs'][k]:raise ValueError(k+' original split changed')
    stars=pd.read_csv(HY/'stars.csv.gz',dtype={k:str for k in ['sectors','reserve','ffi_train','ffi_test']}).fillna({k:'' for k in ['sectors','reserve','ffi_train','ffi_test']})
    v=pd.read_csv(HY/'visits.csv.gz')
    d={}
    for r in v.itertuples(index=False):
        if not r.reserved:d.setdefault(r.tic,{})[int(r.sector)]=r
    for x in stars.itertuples(index=False):
        expected=set(map(int,x.ffi_train.split()))
        forbidden=set(map(int,(x.sectors+' '+x.ffi_test).split()))
        if expected!=set(d.get(x.tic,{})) or expected&forbidden:raise RuntimeError('split')
    return stars,d
def urls(r,v):
    """Ordered alternatives. A different reduction is never an independent observation."""
    t=int(r.tic);g=int(r.source_id);s=int(v.sector)
    if s in set(map(int,(r.sectors+' '+r.ffi_test).split())) or s not in set(map(int,r.ffi_train.split())) or v.reserved or int(v.tic)!=t:
        raise RuntimeError('Forbidden FFI exposure')
    tid=f'{t:016d}';blk='/'.join(tid[i:i+4]for i in range(0,16,4))
    base='https://archive.stsci.edu/hlsps/'
    c=int(v.camera);h=int(v.ccd);stem=str(g)[:14].zfill(16)
    gd='/'.join(stem[i:i+4]for i in range(0,16,4))
    links={
    'spoc':f'{base}tess-spoc/s{s:04d}/target/{blk}/hlsp_tess-spoc_tess_phot_{tid}-s{s:04d}_tess_v1_lc.fits',
    'qlp':f'{base}qlp/s{s:04d}/{blk}/hlsp_qlp_tess_ffi_s{s:04d}-{tid}_tess_v01_llc.fits',
    'tglc':f'{base}tglc/s{s:04d}/cam{c}-ccd{h}/{gd}/hlsp_tglc_tess_ffi_gaiaid-{g}-s{s:04d}-cam{c}-ccd{h}_tess_v1_llc.fits'}
    order=['qlp','spoc','tglc'] if r.tmag<=13.49 else ['tglc','spoc','qlp']
    upper={'qlp':104,'spoc':86,'tglc':55}
    return [(k,links[k])for k in order if s<=upper[k] and (k!='qlp'or r.tmag<13.8)]
def parse(r,v,kind,buf,debug=False):
    if len(buf)%2880 or not buf.startswith(b'SIMPLE'):raise ValueError('not FITS')
    with fits.open(io.BytesIO(buf),memmap=False)as h:
        ph=h[0].header;th=h[1].header;data=h[1].data
        info={k:ph.get(k)for k in 'TICID SECTOR CAMERA CCD GAIADR3 TESSMAG RA_OBJ DEC_OBJ DATA_REL'.split()}
        info.update({k:th.get(k)for k in 'TSTART TSTOP BJDREFI BJDREFF TIMESYS TIMEDEL CROWDSAP FLFRCSAP XPTIME'.split()})
        if debug:print(kind,info,data.names,len(data),flush=True)
        if int(info['SECTOR'])!=int(v.sector) or th.get('BJDREFI')!=2457000 or th.get('BJDREFF',0)!=0 or th.get('TIMESYS')!='TDB':raise ValueError('sector or time')
        if kind=='tglc':
            if int(info['GAIADR3'])!=int(r.source_id):raise ValueError('Gaia ID')
            if info['TICID']and int(info['TICID'])>0 and int(info['TICID'])!=int(r.tic):raise ValueError('TGLC TIC crossmatch')
            p,q='cal_aper_flux','cal_psf_flux'
            valid=(np.asarray(data['TESS_flags'])==0)&(np.asarray(data['TGLC_flags'])==0)
        else:
            if int(info['TICID'])!=int(r.tic):raise ValueError('TIC')
            p=next(k for k in ['PDCSAP_FLUX','DET_FLUX','KSPSAP_FLUX']if k in data.names)
            q='SAP_FLUX'
            valid=(np.asarray(data['QUALITY'])==0)
        if any(info[k]is not None and int(info[k])!=getattr(v,k.lower()) for k in ['CAMERA','CCD']):raise ValueError('detector mismatch')
        t=np.asarray(data['TIME'],dtype='d')
        f=np.asarray(data[p],dtype='d');s=np.asarray(data[q],dtype='d')
        ok=valid&np.isfinite(t)&np.isfinite(f)&np.isfinite(s)
        if debug:print('use',sum(ok),'medians',np.median(f[ok]),np.median(s[ok]),'dt',np.median(np.diff(t[ok]))*86400,flush=True)
        if sum(ok)<220:raise ValueError('sparse valid')
        t=t[ok];f=f[ok];s=s[ok]
        if np.any(np.diff(t)<=0):raise ValueError('time order')
        if min(np.median(s),np.median(f))<=0:raise ValueError('nonpositive')
        step=int(round(np.median(np.diff(t))*86400))
        if step not in [200,600,1800]:raise ValueError('unexpected cadence '+str(step))
        if step==200:
            # Aggregate two adjacent exposures, retaining partial bins.
            ix=np.rint((t-t[0])*86400/step).astype(int)//2
            n=np.bincount(ix);good=n>0
            def bin(x):return np.bincount(ix,weights=x)[good]/n[good]
            t,f,s=map(bin,[t,f,s]);exp=n[good]*step
        else:exp=np.full(len(t),step)
        info.update(p=p,s=q,step=step,nbin=len(t),first=float(t[0]),last=float(t[-1]))
        return np.column_stack([t,f,s,exp]),info
def loc(tic):return FF/f'{tic}.npz'
def read_one(r,seq):
    dest=loc(r.tic)
    if dest.exists():return 0,0,0
    if shutil.disk_usage('.').free<14*2**30:raise RuntimeError('disk space')
    parts=[];info=[];failed=[];total=0
    for sec,v in sorted(seq.items()):
        for label,u in urls(r,v):
            try:
                res=session().get(u,timeout=(8,42));res.raise_for_status()
                b=res.content
                total+=len(b);x,m=parse(r,v,label,b)
                m.update(kind=label,url=u,bytes=len(b),sha256=digest(b),utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
                info.append(m);parts.append(x)
                break
            except Exception as e:
                msg=f'{type(e).__name__} {str(e).split(" for url:")[0][:100]}'
                failed.append((sec,label,msg))
    obs=np.vstack(parts)if parts else np.empty((0,4),'d')
    hdr={'tic':int(r.tic),'allowed':sorted(seq),'records':info,'errors':failed}
    b=io.BytesIO()
    np.savez_compressed(b,t=obs[:,0],p=obs[:,1].astype('f4'),q=obs[:,2].astype('f4'),exp=obs[:,3].astype('u2'),m=np.frombuffer(json.dumps(hdr).encode(),dtype='u1'))
    save(dest,b.getvalue())
    return len(info),len(seq)-len(info),total
def load(tic):
    with np.load(loc(tic))as a:
        h=json.loads(a['m'].tobytes())
        assert h['tic']==tic
        data=[a[k].astype(float)for k in ['t','p','q','exp']]
        i=0
        for m in h['records']:
            j=i+m['nbin']
            yield m,*(v[i:j] for v in data)
            i=j
        assert i==len(data[0])
def take(lo,hi,n):
    FF.mkdir(exist_ok=True)
    stars,allowed=check_inputs()
    t=stars[(stars.nf>0)&(stars.group!='control')]
    rows=[r for r in t.iloc[lo:hi].itertuples(index=False)if not loc(r.tic).exists()]
    print('stars',len(rows),'sectors',sum(int(r.nf)for r in rows),flush=True)
    got=miss=b=0;start=time.monotonic()
    with ThreadPoolExecutor(n)as ex:
        for k in range(0,len(rows),60):
            todo=[ex.submit(read_one,r,allowed[r.tic])for r in rows[k:k+60]]
            for i,f in enumerate(as_completed(todo),1):
                a,c,v=f.result();got+=a;miss+=c;b+=v
                if (i+k)%25==0 or k+i<=5:
                    print(k+i,'stars',got,'got',miss,'empty','MB',round(b/1e6,1),'seconds',round(time.monotonic()-start,1),'free',round(shutil.disk_usage('.').free/2**30,2),flush=True)
    print('finished',got,miss,b,flush=True)
def inspect(n):
    stars,d=check_inputs()
    done=set()
    for r in stars[stars.nf>0].head(n).itertuples(index=False):
        for sec,v in sorted(d[r.tic].items()):
            for k,u in urls(r,v):
                if k in done:continue
                try:
                    q=session().get(u,timeout=30);q.raise_for_status()
                    x,m=parse(r,v,k,q.content,debug=True);done.add(k)
                except Exception as e:print(k,r.tic,sec,repr(e)[:80],flush=True)
                if len(done)==3:return
if __name__=='__main__':
    if sys.argv[1]=='inspect':inspect(int(sys.argv[2]))
    else:take(*map(int,sys.argv[1:4]))
