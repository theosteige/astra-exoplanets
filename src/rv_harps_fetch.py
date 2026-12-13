"""Archive HARPS holdout. Recover DRS headers from ancillary products.

For each night prefer the longest available exposure. The time split is
strictly after all training spectra for that star. Save unmodified headers
and hashes. Read only the first part of a tar when it contains the CCF,
and never extract paths from the tar to the local filesystem.
"""
from rv_eso_fetch import *
from httpdata import ses
import tarfile,warnings
HF=O/'harps';HF.mkdir(exist_ok=True)
def inspect(b,r):
    best=None;pairs={}
    with tarfile.open(fileobj=io.BytesIO(b),mode='r:')as tar:
        while True:
            try:f=tar.next()
            except (tarfile.TarError,IOError):break
            if f is None:break
            isbis='_bis_' in f.name
            if not f.isfile()or not (isbis or '_ccf_' in f.name)or not f.name.endswith('_A.fits'):continue
            if f.offset_data+f.size>len(b)or f.size>2.e6:continue
            buf=tar.extractfile(f).read()
            if buf[:6]!=b'SIMPLE':continue
            with fits.open(io.BytesIO(buf),memmap=False)as x:
                h=x[0].header
                if 'ESO DRS CCF RVC'not in h:continue
                assert abs(h['MJD-OBS']-r.t_min)<.003
                assert abs(h['ESO DRS BJD']-2400000.5-r.t_min)<.05
                item=dict(fname=f.name,offset=f.offset_data,size=f.size,bis=isbis,checksum=int(x[0].verify_checksum()),datasum=int(x[0].verify_datasum()),member_sha256=sha(buf))
                item['declared_datasum']=str(h.get('DATASUM','')).strip()
                if item['checksum']==0 or (item['datasum']==0 and item['declared_datasum']!='0'):raise ValueError(('integrity',item))
                # Some HARPS members have a placeholder DATASUM of 0 and
                # no CHECKSUM, even on an earlier catalog calibration file.
                # Only consume headers. Require separate BIS and CCF members
                # reporting identical RV, mask, and time in this case.
                # Several targets have multiple correlation masks in one tar.
                # Match the first complete simultaneous same-mask pair.
                code=(h['ESO DRS CCF MASK'],h['MJD-OBS'])
                pairs.setdefault(code,{})[isbis]=(item,h)
                if len(pairs[code])==2:
                    selected,other=pairs[code][True],pairs[code][False]
                    for fld in ['ESO DRS BJD','ESO DRS CCF RVC','ESO DRS CCF MASK','MJD-OBS']:
                        assert selected[1][fld]==other[1][fld]
                    selected[0]['crossmatch']=other[0]
                    return selected
    for by in pairs.values():
        for best in by.values():
            if best[0]['datasum']==1:return best
    return None
def one(r):
    tag=r.obs_publisher_did.split('?')[-1]
    f=HF/str(r.tic)/(tag+'.hdr.gz')
    if f.exists():return
    guard();st=time.monotonic()
    b=document(r.access_url,f.with_name(tag+'.xml.gz'),lambda b:b'VOTABLE'in b,gz=True)
    a=parse_single_table(io.BytesIO(b)).to_table().to_pandas()
    assert a.ID.iloc[0]==r.obs_publisher_did
    t=a[a.eso_category=='ANCILLARY.HARPSTAR']
    if len(t)!=1:raise ValueError(('products',r.tic,len(t),tag))
    rec=t.iloc[0]
    url=rec.access_url
    assert url.startswith('https://dataportal.eso.org/dataPortal/file/ADP.') and rec.content_length<50.e6
    for partial in [True,False]:
        headers={'Range':'bytes=0-655359'} if partial else {}
        res=ses().get(url,headers=headers,timeout=(15,155));res.raise_for_status()
        b=res.content
        if res.status_code==206:assert res.headers['Content-Range'].startswith('bytes 0-')
        else:assert len(b)==int(rec.content_length)
        found=inspect(b,r)
        if found is not None or res.status_code==200:break
    if found is None:raise ValueError(('missing',tag))
    item,h=found
    buf=h.tostring(sep='\n',padding=False).encode()
    info=dict(tic=int(r.tic),night=int(r.night),obs=tag,url=url,content_range=res.headers.get('Content-Range'),size_downloaded=len(b),
       sha256=sha(b),header_sha256=sha(buf),time=time.time(),**item)
    save(f.with_suffix('.gz.json'),json.dumps(info,indent=1).encode())
    save(f,gzip.compress(buf,4))
    print('ok',r.tic,tag,h.get('OBJECT'),h['ESO DRS CCF MASK'],len(b),h.get('ESO DRS VERSION'),h['ESO DRS BJD'],h['ESO DRS CCF RVC'],item['bis'],round(time.monotonic()-st,1),flush=True)
def select(mode='primary'):
    q=check()
    z=pd.read_csv(LOCK/'peaks.csv')
    s=z[(z.priority==1)&z.good].merge(q[['HARPS','ESPRESSO']],left_on='tic',right_index=True)
    a=pd.read_csv(LOCK/'metadata.csv')
    a=a[(a.instrument_name=='HARPS')&a.tic.isin(s[s.HARPS>=8].tic)].copy()
    a=a.sort_values(['t_exptime','t_min'],ascending=[False,True])
    a['rank']=a.groupby(['tic','night']).cumcount()
    if mode=='primary':a=a[a['rank']==0].copy()
    a['score']=a.tic.map(s.set_index('tic').rank_score)
    order=[87418452,126584063,49644110,92226990,39554091,266716010,173079045,333606239,423442495,76399157,169248301]
    a['order']=a.tic.map({v:j for j,v in enumerate(order)}).fillna(len(order))
    return a.sort_values(['rank','order','score','tic','t_min'],ascending=[True,True,False,True,True]).reset_index(drop=True)
def run(lo,hi,n,mode='primary'):
    a=select(mode).iloc[lo:hi]
    print('selected',len(a),a.tic.nunique(),flush=True)
    errs=parallel(lambda i:one(a.loc[i]),a.index,n)
    print('end',len(a),errs,flush=True)
if __name__=='__main__':
    for x in sys.argv[1:]:
        k=x.split(':');run(*map(int,k[:3]),*k[3:])

