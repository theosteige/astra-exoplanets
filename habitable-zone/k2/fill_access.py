"""Typed acquisition for one fixed, hash-sealed K2 plus FFI experiment."""
from pathlib import Path
from functools import lru_cache
import datetime,gzip,io,json,os,re,sys,zipfile,shutil,subprocess
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from fill_plan import PLAN,OUT,SCOPE,A,D,PIXELS,TGLC,SCIENCE,CONTROL,sha,read,emit,pin,save
from acquire import stamp,session,retrieve,sample
from coherent_data import offline,scale
from search import CAD,series
import continuation_fetch,everest_fetch

DATA=A/'fill'
AUTH=OUT/'authorized.json'
ACTIVE=None


@lru_cache()
def roster():
    x=read(PLAN/'sample.csv')
    v=pd.read_csv(PLAN/'tess.csv',dtype={'epic':str,'tid':str,'dr3':str})
    y=read(PLAN/'k2.csv')
    h=pd.read_csv(PLAN/'tglc_controls.csv',dtype={'tid':str,'dr3':str})
    cp=json.loads((PLAN/'pixel_controls.json').read_bytes())
    assert set(x.epic)==set(SCIENCE)and len(x)==6 and x.tid.is_unique and x.dr3.is_unique
    assert set(x.registration)=={'discovery'}and set(x.all_nonlisted)=={'reserved'}
    assert (x.guard_sep>315.).all()and (x.nearest.fillna(99.)>20.).all()
    assert len(v)==14 and not v.duplicated(['epic','sector']).any()
    assert (v[v.role=='reserve'].url.isna()).all()
    v=v[v.role=='discovery'].copy()
    assert len(v)==9 and set(v.method)=={'TGLC','TESSCut'}
    base=sample()
    for r in x.itertuples():
        t,obs=SCIENCE[r.epic]
        assert t==r.tid and base[int(r.epic)].train==(r.train,)and base[int(r.epic)].test==(r.test,)
        assert (r.train,r.test)==((5,18)if r.epic=='211407372'else(6,17))
        q=v[v.epic==r.epic]
        assert tuple(q.sector)==obs and set(q.tid)=={t}and set(q.dr3)=={str(r.dr3)}
    for a in v.itertuples():
        if a.method=='TGLC':
            assert a.sector in (7,34,45,46)and a.bytes>20000
            assert a.url.startswith('https://stpubdata.s3.amazonaws.com/mast/hlsp/tglc/')and a.url.endswith('_llc.fits')
            assert f'gaiaid-{a.dr3}-s{a.sector:04d}-cam{int(a.camera)}-ccd{int(a.ccd)}_'in a.url
        else:
            assert a.sector==91 and a.camera==2 and a.ccd in (3,4)
            assert a.url==f'https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={a.ra:.8f}&dec={a.dec:.8f}&x=7&y=7&units=px&sector=91'
    assert set(y.epic)==set(SCIENCE)|set(map(str,CONTROL))and len(y)==9
    for a in y.itertuples():
        assert (a.campaign,)==base[int(a.epic)].train and a.campaign in (5,6)
        assert (a.role=='known')==(int(a.epic)in CONTROL)
        assert a.source==('everest2'if a.epic=='211407372'else'everest')
    assert set(h.tid)==set(TGLC)and len(h)==37
    assert all(sorted(h[h.tid==t].sector)==ls for t,ls in TGLC.items())
    assert {(u['tic'],u['sector']):u['sha256']for u in cp}==PIXELS and len(cp)==5
    return x,v,y,h,cp


def check(digest):
    if not __debug__:raise RuntimeError('Integrity assertions required')
    body=(PLAN/'registration.json').read_bytes()
    if digest!=sha(body):raise ValueError('Independently verified digest required')
    q=json.loads(body)
    assert q['scope']==SCOPE
    for path,h in q['inputs'].items():
        if sha(Path(path).read_bytes())!=h:raise ValueError('Changed '+path)
    roster()
    print('Verified',digest,len(q['inputs']),'inputs',flush=True)
    return q


def authorize(digest,online=False):
    global ACTIVE
    check(digest)
    f=json.loads(AUTH.read_bytes())
    assert f['registration']==digest and f['scope']==SCOPE and f['clearance']=='discovery'
    assert re.fullmatch('[0-9a-f]{40}',f['private_remote'])
    ts=[datetime.datetime.fromisoformat(f[k].replace('Z','+00:00'))for k in ('verified_utc','released_utc')]
    assert ts[0]<=ts[1]<=datetime.datetime.now(datetime.timezone.utc)
    if not online:sys.addaudithook(offline)
    ACTIVE='online'if online else'offline'


def k2(epic):
    assert ACTIVE
    r,=roster()[2].loc[lambda z:z.epic.eq(epic)].itertuples()
    e=int(epic);c=int(r.campaign)
    module=continuation_fetch if r.source=='everest2'else everest_fetch
    path,record=module.source(e,c)
    assert record['sha256']==r.FCOR and record['url']==r.FCOR_prefix and sha(path.read_bytes())==r.FCOR_npz
    with np.load(path,allow_pickle=False)as z:
        t,f,flags=z['t'],z['f'],z['q'].astype(int)
    b,v=retrieve(e,c)
    assert sha(b)==r.SFF==v['sha256']and v['url']==r.SFF_text and v['mode']=='train'
    u,y=series(b)
    resets=t[(flags&1572864)!=0]
    sel=(flags&(1130799|8192|2048))==0
    t,f=t[sel],f[sel]
    assert len(t)>200 and len(u)>200 and np.all(np.diff(t)>0.)and np.all(np.diff(u)>0.)
    f=(f/np.median(f)-1.)*1.e6
    idx=np.clip(np.searchsorted(u,t),1,len(u)-1)
    idx-=abs(t-u[idx-1])<abs(t-u[idx])
    shared=abs(t-u[idx])<.0001
    assert len(set(idx[shared]))==sum(shared)
    mixed=f.copy();mixed[shared]=.75*f[shared]+.25*y[idx[shared]]
    gaps=.5*(t[1:]+t[:-1])[np.diff(t)>1.5*CAD]
    return dict(mix=(t,mixed,CAD),fc=(t,f,CAD),ss=(u,y,CAD)),np.unique(np.r_[resets,gaps])


def room():
    used=int(subprocess.check_output(['du','-sk','.'],text=True).split()[0])
    if used>2*1024*1024-6400 or shutil.disk_usage('.').free<10*2**30:raise RuntimeError('Storage limit')


def fetch(url,tag,kind):
    assert ACTIVE=='online'
    def permit():
        x,v,_,h,cp=roster()
        if kind=='TGLC':return url in set(v[v.method=='TGLC'].url)|set(h.url)
        return kind=='TESSCut'and url in set(v[v.method=='TESSCut'].url)|{a['url']for a in cp}
    if not permit():raise ValueError('URL outside the registered allocation')
    history=[]
    for j in range(3):
        row=dict(url=url,kind=kind,began=stamp())
        try:
            with session().get(url,timeout=(15,185),allow_redirects=False)as r:
                row.update(status=r.status_code,ended=stamp(),bytes=len(r.content))
                if r.status_code!=200:raise IOError('status '+str(r.status_code))
                if kind=='TGLC':
                    b=r.content
                else:
                    assert r.content.startswith(b'PK')and len(r.content)<70000000
                    with zipfile.ZipFile(io.BytesIO(r.content))as z:
                        name,=z.namelist()
                        assert name.endswith('.fits')and z.getinfo(name).file_size<80000000
                        b=z.read(name)
                    row.update(product=name,zip_sha256=sha(r.content))
                assert b.startswith(b'SIMPLE')and len(b)%2880==0
                row.update(raw_sha256=sha(b),fits_bytes=len(b));history.append(row)
                break
        except Exception as exc:
            row.update(ended=stamp(),error=type(exc).__name__)
            history.append(row)
    log=OUT/'network'
    name=log/(tag+'.json')
    if not name.exists():save(name,history)
    else:save(DATA/'replay'/(tag+'_'+str(len(list((DATA/'replay').glob(tag+'_*.json'))))+'.json'),history)
    if 'raw_sha256'not in history[-1]:raise RuntimeError('Unavailable '+tag)
    return b,history[-1]


def tglc_array(b,r):
    assert len(b)==int(r.size if hasattr(r,'size')else r.bytes)
    with fits.open(io.BytesIO(b),memmap=False)as f:
        p=f[0].header;h=f[1].header
        assert int(p['GAIADR3'])==int(r.dr3)and int(p['SECTOR'])==r.sector
        assert int(p['CAMERA'])==r.camera and int(p['CCD'])==r.ccd
        assert h['BJDREFI']==2457000 and h['TIMESYS']=='TDB'
        sep=np.hypot((p['RA_OBJ']-r.ra)*np.cos(np.deg2rad(r.dec)),p['DEC_OBJ']-r.dec)*3600.
        assert sep<1. or str(r.tid)in TGLC
        a=f[1].data
        z=np.rec.fromarrays([a['time'].astype('f8'),a['cal_aper_flux'].astype('f4'),a['cal_psf_flux'].astype('f4'),
              (a['TESS_flags']!=0).astype('u1')+2*(a['TGLC_flags']!=0).astype('u1')],names='t,a,p,f')
        finite=z.t[np.isfinite(z.t)]
        assert len(finite)>120 and np.all(np.diff(finite)>0.)
        return z


def known_tglc(tic,root):
    assert ACTIVE
    entries=roster()[3].loc[lambda z:z.tid.eq(tic)]
    assert len(entries)==len(TGLC[tic])
    g=entries.dr3.unique().item()
    path=root/'ttv/ridge/controls'/(g+'.npz')
    if not path.exists():path=DATA/'calibration'/(g+'.npz')
    expected=entries.npz.unique().item()
    if not path.exists():
        items={}
        for r in entries.itertuples():
            b,_=fetch(r.url,'control_'+tic+'_'+str(r.sector),'TGLC')
            assert sha(b)==r.sha256
            items[str(r.sector)]=tglc_array(b,r)
        u=io.BytesIO();np.savez_compressed(u,**items)
        if sha(u.getvalue())!=expected:raise ValueError('Different extracted control archive')
        pin(path,u.getvalue())
    assert sha(path.read_bytes())==expected
    with np.load(path,allow_pickle=False) as f:
        assert set(map(int,f.files))==set(TGLC[tic])
        return {int(k):np.array(f[k],copy=True)for k in f.files}


def pixels(b,request):
    t,s,c,h,side,ra,de=(request[k]for k in ('tic','sector','camera','ccd','side','ra','dec'))
    center=(side-1)*.5
    with fits.open(io.BytesIO(b),memmap=False)as hd:
        hdr,ext=hd[0].header,hd[1].header
        assert (hdr['SECTOR'],hdr['CAMERA'],hdr['CCD'])==(s,c,h)
        assert ext['TIMESYS']=='TDB'and ext['BJDREFI']==2457000 and ext.get('BJDREFF',0.)==0.
        assert abs(ext['TIMEPIXR']-.5)<.001
        wc=WCS(hd[2].header,naxis=2)
        cx,cy=map(float,wc.world_to_pixel_values(ra,de))
        assert max(abs(cx-center),abs(cy-center))<1.65
        a={k:np.array(hd[1].data[k])for k in ['TIME','TIMECORR','QUALITY','FLUX','FLUX_ERR','CADENCENO']}
        assert a['FLUX'].shape[1:]==(side,side)
        ok=(a['QUALITY']==0)&np.isfinite(a['TIME'])&np.isfinite(a['TIMECORR'])
        assert ok.sum()>80 and np.all(np.diff(a['TIME'][ok])>0.)
        physical={key:sha(val.tobytes())for key,val in a.items()}
        stable=hd[2].header.copy()
        for key in ('DATE','CHECKSUM','DATASUM'):stable.remove(key,ignore_missing=True,remove_all=True)
        physical['wcs']=sha(stable.tostring().encode())
        # Match the seven-pixel science footprints in all controls.
        cut=(side-7)//2
        for key in ('FLUX','FLUX_ERR'):a[key]=a[key][:,cut:cut+7,cut:cut+7].copy()
        data=dict(tic=int(t),sector=int(s),camera=int(c),ccd=int(h),side=side,ra=ra,dec=de,
           samples=len(ok),quality0=int(ok.sum()),cadence_days=ext['TIMEDEL'],physical=physical,
           col_stamp=cx-cut,row_stamp=cy-cut)
    return a,data


def control_pixels(root):
    assert ACTIVE
    for entry in roster()[4]:
        t,s=entry['tic'],entry['sector']
        assert (t,s)in PIXELS
        p=root/'external_pixels'/str(t)/f'{s}.fits'
        backup=DATA/'calibration'/f'{t}_{s}.fits.gz'
        if p.exists():
            b=p.read_bytes()
        elif backup.exists():
            b=gzip.decompress(backup.read_bytes())
        else:
            b,_=fetch(entry['url'],'control_'+str(t)+'_'+str(s),'TESSCut')
            pin(backup,gzip.compress(b,compresslevel=2,mtime=0))
        data,info=pixels(b,dict(entry,side=15))
        assert info['physical']==entry['physical']and info['quality0']==entry['quality0']
        assert abs(info['cadence_days']-entry['cadence_days'])<1.e-9
        if p.exists():assert sha(b)==entry['sha256']
        yield entry,data,info


def science(tic,sector):
    assert ACTIVE
    v=roster()[1]
    r,=v[(v.tid==tic)&(v.sector==sector)].itertuples()
    name=f'{tic}_{sector}'
    path=DATA/(name+'.fits.gz')
    ledger=OUT/'receipts'/(name+'.json')
    acquired=None
    if path.is_file():
        b=gzip.decompress(path.read_bytes())
        assert ledger.is_file()
    else:
        if ACTIVE!='online':raise FileNotFoundError(path)
        room()
        b,acquired=fetch(r.url,name,r.method)
    if r.method=='TGLC':
        content=tglc_array(b,r)
        m=dict(tic=int(tic),sector=sector,camera=int(r.camera),ccd=int(r.ccd),samples=len(content),
               quality0=int((content['f']==0).sum()),physical=sha(content.tobytes()))
    else:
        content,m=pixels(b,dict(tic=tic,sector=sector,camera=r.camera,ccd=r.ccd,side=7,ra=r.ra,dec=r.dec))
    if ledger.exists():
        old=json.loads(ledger.read_bytes())
        assert old['url']==r.url and old['method']==r.method and old['summary']==m
        if r.method=='TGLC':assert sha(b)==old['sha256']
    else:
        assert acquired is not None and acquired['raw_sha256']==sha(b)
        save(ledger,dict(method=r.method,url=r.url,sha256=sha(b),received=acquired['ended'],summary=m))
    if not path.exists():pin(path,gzip.compress(b,compresslevel=2,mtime=0))
    return content,m


def restore(root):
    x,v,y,h,cp=roster()
    for r in y.itertuples():k2(r.epic)
    for t in sorted(TGLC):known_tglc(t,root)
    for entry,data,info in control_pixels(root):print('pixel control',entry['tic'],entry['sector'],flush=True)
    for r in v.itertuples():
        _,m=science(r.tid,r.sector)
        print(r.epic,r.tid,r.sector,r.method,m['samples'],m['quality0'],flush=True)
    names=sorted((OUT/'receipts').glob('*.json'))
    assert len(names)==9
    save(OUT/'source.json',{str(f):sha(f.read_bytes())for f in names})


if __name__=='__main__':
    if sys.argv[2]=='--check':check(sys.argv[1])
    elif sys.argv[2]in ('--restore','--offline'):
        authorize(sys.argv[1],online=sys.argv[2]=='--restore')
        restore(Path(sys.argv[3]))
    else:raise ValueError('Require explicit action')
