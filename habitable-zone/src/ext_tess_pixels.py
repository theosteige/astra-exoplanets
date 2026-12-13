"""TESSCut retrieval and response calibration for a K2-to-TESS forecast.

Science pixels cannot be requested by the control command. Times are BTJD.
All sky positions are propagated from the explicit reference epoch in the
frozen field files. No archive cutout is considered a separate observation
when it uses photons from the same sector and detector.
"""
from k2_fields import TIC,TOP,PAPER,PRED,OBS,file_sha,Path,json,math,csv,sys
from cut_train import addtime,session,digest,save,fits,io,time,now,np,pd,zipfile,re,ThreadPoolExecutor,WCS
from footprint import project
from functools import lru_cache
import itertools
from bs4 import BeautifulSoup
from scipy.interpolate import RectBivariateSpline

BOX=15
HERE=PAPER/'tess'
RAW=Path('external_pixels')
PRFBASE='https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/'
def field(x):
    p=PAPER/'fields'/f"{x['tic']}.csv"
    assert file_sha(p)==x['field_sha256']
    t=pd.read_csv(p,dtype={'source_id':str})
    k=t[t.source_id==x['source_id']]
    assert len(k)==1
    return pd.concat([k,t[t.source_id!=x['source_id']]],ignore_index=True)
def propagate(frame,when):
    a=frame.ra.to_numpy();b=frame.dec.to_numpy()
    dt=(when+2457000.-2451545.)/365.25+2000.-frame.ref_epoch.to_numpy()
    return (a+frame.pmra.fillna(0).to_numpy()*dt/3.6e6/np.cos(np.radians(b)))%360.,b+frame.pmdec.fillna(0).to_numpy()*dt/3.6e6
def fields():
    return json.loads((PAPER/'fields.json').read_text())
def design():
    HERE.mkdir(exist_ok=True,parents=True)
    rows=[];jobs=[]
    for x in fields():
        f=field(x);a,b=propagate(f,389.)
        rows.append(dict(tic=int(x['tic']),ra16=a[0],dec16=b[0],pmra=float(f.pmra.iloc[0]),pmdec=float(f.pmdec.iloc[0])))
    table=pd.DataFrame(rows)
    v=pd.concat([project(table,sec,sec)for sec in [46,91]])
    for x in fields():
        for sec in x['sectors']:
            tic=x['tic']
            r,=v[(v.tic==tic)&(v.sector==sec)].to_dict('records')
            ra,de=propagate(field(x),r['midpoint'])
            jobs.append(dict(**r,ra=ra[0],dec=de[0],role=x['role'],label=x['label']))
    assert {(d['tic'],d['sector'])for d in jobs if d['role']=='control'}=={(k,s)for k,secs in OBS.items()for s in secs}
    assert [(d['sector'],d['camera'],d['ccd'])for d in jobs if d['role']=='reserved']==[(46,4,3),(91,1,1)]
    q=HERE/'geometry.json';b=(json.dumps(jobs,indent=2,allow_nan=False)+'\n').encode()
    if q.exists():assert q.read_bytes()==b
    else:save(q,b)
    return jobs
def jobs():return json.loads((HERE/'geometry.json').read_bytes())
def cached(url,path):
    if path.is_file():
        b=path.read_bytes()
        assert digest(b)==json.loads(path.with_suffix(path.suffix+'.meta').read_text())['sha256']
        return b
    r=session().get(url,timeout=(15,75));r.raise_for_status();b=r.content
    path.parent.mkdir(exist_ok=True,parents=True)
    save(path,b);save(path.with_suffix(path.suffix+'.meta'),json.dumps(dict(url=url,sha256=digest(b),bytes=len(b),utc=now()),indent=2).encode())
    return b
@lru_cache(None)
def refs(c,d):
    sub=f'cam{c}_ccd{d}/';p=RAW/'models'/f'prf_{c}_{d}.html'
    raw=cached(PRFBASE+sub,p)
    result={}
    for x in BeautifulSoup(raw,'html.parser').select('a[href]'):
        s=x['href'].split('/')[-1]
        item=re.fullmatch(r'tess(\d+)-prf-(\d)-(\d)-row(\d+)-col(\d+).fits',s)
        if not item:continue
        _,cam,ccd,y,u=map(int,item.groups());assert cam==c and ccd==d
        result[y,u]=sub+s
    if len(result)!=25:raise ValueError((c,d,len(result)))
    return result
def bracket(q,x):
    q=sorted(set(q));j=min(max(1,np.searchsorted(q,x)),len(q)-1)
    b,a=q[j],q[j-1];s=float(np.clip((x-a)/(b-a),0.,1.))
    return [(a,1.-s),(b,s)]
def response(row,expected=None):
    c=row['camera'];d=row['ccd'];index=refs(c,d) if not expected else {(z['row'],z['col']):z['file']for z in expected}
    ys=bracket([z[0]for z in index],row['row']);xs=bracket([z[1]for z in index],row['col'])
    interp=np.zeros((117,117));manifest=[]
    for (i,fy),(j,fx)in itertools.product(ys,xs):
        n=index[i,j];buf=cached(PRFBASE+n,RAW/'models'/n)
        with fits.open(io.BytesIO(buf),memmap=False)as h:
            v=h[0].header
            assert (v['CAM'],v['CCD'],v['CCD_RREF'],v['CCD_CREF'],v['NSAMP'])==(c,d,i,j,9)
            assert abs(h[0].data.sum()-81.)<.1
            interp+=fy*fx*h[0].data
        manifest.append(dict(row=i,col=j,file=n,weight=fx*fy,sha256=digest(buf)))
    if expected:assert manifest==expected
    u=np.arange(-58.,59.)/9.
    spline=RectBivariateSpline(u,u,interp)
    def prf(dx,dy):
        inside=(abs(dy)<=u[-1])&(abs(dx)<=u[-1])
        return np.where(inside,spline.ev(dy,dx),0.)
    return prf,manifest
def setup():
    work=design()
    def run(r):
        key=f"{r['tic']}/{r['sector']}"
        _,m=response(r);print(key,len(m),flush=True)
        return key,m
    # Acquire all optical models without requesting any stellar measurements.
    with ThreadPoolExecutor(3)as pool:data=dict(pool.map(run,work))
    p=HERE/'prf.json';b=(json.dumps(data,indent=2)+'\n').encode()
    if p.exists():assert p.read_bytes()==b
    else:save(p,b)
def local(r):return RAW/str(r['tic'])/f"{r['sector']}.fits"
def attest(r):
    science=r['tic']==TIC
    if science:
        assert r['role']=='reserved'
        from ext_forecast import verify
        v=verify()
        assert r in v['jobs']
    else:
        assert r['role']=='control'and r['tic']in OBS and r['sector']in OBS[r['tic']]
        assert abs(r['ra']-199.6731)>1.
def read(r,expect=None):
    attest(r)
    p=local(r);metadata=p.with_suffix('.json');sec=r['sector']
    url=f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={r['ra']:.8f}&dec={r['dec']:.8f}&x={BOX}&y={BOX}&units=px&sector={sec}"
    if p.exists()and metadata.exists():
        receipt=json.loads(metadata.read_text());b=p.read_bytes()
        assert digest(b)==receipt['sha256'] and url==receipt['url']
    else:
        started=now()
        res=session().get(url,timeout=(20,190));res.raise_for_status()
        if res.content[:2]!=b'PK':raise IOError(res.text[:100])
        with zipfile.ZipFile(io.BytesIO(res.content))as z:
            name,=z.namelist()
            b=z.read(name)
        receipt=dict(tic=r['tic'],sector=sec,camera=r['camera'],ccd=r['ccd'],url=url,product=name,
                     started=started,completed=now(),sha256=digest(b),bytes=len(b))
    with fits.open(io.BytesIO(b),memmap=False)as h:
        hdr=h[0].header;ext=h[1].header
        assert (hdr['SECTOR'],hdr['CAMERA'],hdr['CCD'])==(sec,r['camera'],r['ccd'])
        assert ext['TIMESYS']=='TDB'and ext['BJDREFI']==2457000 and ext.get('BJDREFF',0.)==0.
        assert abs(ext['TIMEPIXR']-.5)<.001
        wcs=WCS(h[2].header,naxis=2)
        cx,cy=map(float,wcs.world_to_pixel_values(r['ra'],r['dec']))
        assert max(abs(cx-7),abs(cy-7))<1.65
        v={k:np.array(h[1].data[k])for k in ['TIME','TIMECORR','QUALITY','FLUX','FLUX_ERR','CADENCENO']}
        assert v['FLUX'].shape[1:]==(BOX,BOX)
        v['epoch']=addtime(v['TIME'],v['TIMECORR'],r['ra'],r['dec'])
        k=np.isfinite(v['epoch'])&(v['QUALITY']==0)
        assert k.sum()>80 and np.all(np.diff(v['epoch'][k])>0.)
        channels={key:digest(val.tobytes())for key,val in v.items()if key!='epoch'}
        # CFITSIO stamps per-request CHECKSUM values and generation times.
        # Preserve all WCS and flux bytes. The full-file hash is retained as well.
        stable=h[2].header.copy()
        for key in ['DATE','CHECKSUM','DATASUM']:stable.remove(key,ignore_missing=True,remove_all=True)
        verify_input={**channels,'wcs':digest(stable.tostring().encode())}
        receipt.update(samples=len(k),quality0=int(k.sum()),cadence_days=ext['TIMEDEL'],physical=verify_input)
    if expect and receipt['sha256']!=expect['sha256']:
        # Regenerated TESSCut creation dates may differ.
        assert receipt['physical']==expect['physical']and receipt['url']==expect['url']
        assert abs(receipt['cadence_days']-expect['cadence_days'])<1.e-9
    if not metadata.exists()or not p.exists():
        p.parent.mkdir(exist_ok=True,parents=True);save(p,b);save(metadata,(json.dumps(receipt,indent=2)+'\n').encode())
    return receipt,v,wcs
def control_data():
    def go(r):
        a,v,w=read(r)
        print(r['label'],r['sector'],a['quality0'],a['sha256'][:11],flush=True)
        return a
    planned=[r for r in jobs()if r['role']=='control']
    with ThreadPoolExecutor(2)as pool:rr=list(pool.map(go,planned))
    p=HERE/'control_receipts.json'
    if not p.exists():save(p,(json.dumps(rr,indent=2)+'\n').encode())
    else:
        originals=json.loads(p.read_bytes())
        for a,b in zip(originals,rr,strict=True):assert a['physical']==b['physical']
if __name__=='__main__':
    if sys.argv[1]=='setup':setup()
    elif sys.argv[1]=='controls':control_data()
    elif sys.argv[1]=='geometry':design()
    else:raise ValueError('Use the locked experiment to query the science star.')
