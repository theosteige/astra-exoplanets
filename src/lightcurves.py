"""Fetch SPOC two-minute light curves and keep native cadence science columns, compressed."""
from sector import *
from astropy.io import fits
import io,traceback
CURVE=Path('data/lc')
FIELDS=['TIME','CADENCENO','QUALITY','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_FLUX','SAP_FLUX_ERR','SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2']
def links(tic,sector,file):
    lab=f'{tic:016}'
    tail=f'tid/s{sector:04}/'+('/'.join(lab[i:i+4] for i in range(0,16,4)))+'/'+file
    return ['https://stpubdata.s3.amazonaws.com/tess/public/'+tail,
            'https://archive.stsci.edu/missions/tess/'+tail,
            'https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/'+file]
def cache(tic,sector):
    return CURVE/str(tic)/f'{sector:03d}.npz'
def fitscheck(h,buf):
    # Some SPOC extensions contain CHECKSUM but no DATASUM. Check all raw
    # 32-bit words, including the FITS header and padding (end-around carry).
    h0=h.fileinfo()
    start=h0['hdrLoc'];end=h0['datLoc']+h0['datSpan']
    if len(buf)<end or end%2880:raise ValueError('truncated HDU')
    val=int(np.frombuffer(buf[start:end],dtype='>u4').sum(dtype='u8'))
    while val>>32:val=(val>>32)+(val & 0xffffffff)
    return val==0xffffffff
def readproduct(row):
    tic,sector,file=row
    guard()
    for url in links(tic,sector,file):
        try:
            r=ses().get(url,timeout=(10,60))
            if r.status_code==200 and r.content[:6]==b'SIMPLE':break
        except requests.RequestException:continue
    else:raise ValueError('no good source')
    buf=r.content;h0=['OBJECT','TICID','TESSMAG','TEFF','LOGG','RADIUS','RA_OBJ','DEC_OBJ','SECTOR','CAMERA','CCD','DATA_REL','PROCVER','CHECKSUM']
    h1=['CROWDSAP','FLFRCSAP','BJDREFI','BJDREFF','TIMESYS','TIMEDEL','TSTART','TSTOP','CDPP0_5','CDPP1_0','CDPP2_0']
    with fits.open(io.BytesIO(buf),memmap=False) as h:
        assert h[0].header['TICID']==tic and h[0].header['SECTOR']==sector
        assert h[1].header['BJDREFI']==2457000 and h[1].header['TIMESYS']=='TDB'
        etag=r.headers.get('ETag','').strip('"')
        if re.fullmatch('[0-9a-f]{32}',etag) and hashlib.md5(buf).hexdigest()!=etag:raise ValueError('ETag mismatch')
        if not all(fitscheck(z,buf) for z in h if 'CHECKSUM' in z.header):raise ValueError('raw HDU checksum mismatch')
        a=h[1].data
        hdr={k:h[j].header.get(k) for j,cols in enumerate((h0,h1)) for k in cols}
        hdr.update(etag=etag,archive_url=url,archive_sha256=sha(buf),nbyte=len(buf),time=time.time(),file=file)
        # Preserve exact native FITS values. Astropy uses >f4 or >f8 for most fields.
        data={z:np.asarray(a[z]).astype(a[z].dtype.newbyteorder('=')) for z in FIELDS}
        hdr['nrows']=len(a)
        hdr['valid']=int(np.sum(np.isfinite(a['TIME']+a['PDCSAP_FLUX'])&(a['QUALITY']==0)))
    return data,hdr
def get(row):
    tic,sector,file=row
    p=cache(tic,sector)
    if p.exists():return
    data,hdr=readproduct(row)
    out=io.BytesIO()
    np.savez_compressed(out,**data)
    hdr['extracted_sha256']=sha(out.getvalue())
    save(p.with_suffix('.json'),json.dumps(hdr,indent=1,default=str).encode())
    save(p,out.getvalue())
def getobs(names):
    names=pd.Series(names,dtype='i8').drop_duplicates()
    ob=obs()
    rows=ob[ob.tic.isin(names)].copy()
    order={v:i for i,v in enumerate(names)}
    rows['rank']=rows.tic.map(order)
    return list(rows.sort_values(['rank','sector'])[['tic','sector','file']].itertuples(index=False,name=None))
def run(names,n=4):
    rows=getobs(names)
    print(len(names),'targets,',len(rows),'curves requested',flush=True)
    failed=[]
    t0=time.monotonic()
    rows=[r for r in rows if not cache(*r[:2]).exists()]
    for i in range(0,len(rows),48):
        guard()
        failed+=parallel(get,rows[i:i+48],n)
        print('fetched',min(i+48,len(rows))-len(failed),'of',len(rows),round(time.monotonic()-t0,2),'seconds, failed',len(failed),'free GiB',round(disk_usage('.').free/1024**3,2),flush=True)
        if len(failed)>10:break
    if failed:print('missing',failed[:15],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='tic':run([int(k) for k in sys.argv[2:]])
    else:
        names=pd.read_csv('results/'+sys.argv[1]+'.csv').tic.astype('int64').to_list()
        run(names[int(sys.argv[2]):int(sys.argv[3])],int(sys.argv[4]) if len(sys.argv)>4 else 4)
