"""Range-read 20 s TESS postage stamps, independently of the two-minute pixel products.
Verify exact byte ranges, object identity, cadence numbers and timing against the
checksum-tested light curves. The full pixels HDU is not fetched or checksummed.
"""
from hip_pixels import *
from hip_other import P
FD=IN/'fastpixels'
FD.mkdir(exist_ok=True)
def fetch_windows(sec):
    fn=FD/f'{sec}.npz'
    if fn.exists():return fn
    guard()
    meta=json.load(open(P/f's{sec:04d}_fast.json'))
    u=meta['archive_url'].replace('fast-lc','fast-tp')
    ranges=[];state={}
    def block(a,b):
        r=ses().get(u,headers={'Range':f'bytes={a}-{b-1}'},timeout=(15,100))
        r.raise_for_status()
        start,end=r.headers['Content-Range'].split('/')
        assert r.status_code==206 and start==f'bytes {a}-{b-1}' and len(r.content)==b-a
        etag=r.headers.get('ETag')
        if state:assert state['etag']==etag and state['size']==int(end)
        else:state.update(etag=etag,size=int(end),time=time.time(),url=u)
        ranges.append(dict(start=a,end=b,sha256=sha(r.content)))
        return r.content
    hb=block(0,63360)
    d=io.BytesIO(hb)
    H=fits.Header.fromfile(d);h=fits.Header.fromfile(d)
    loc=d.tell();size=h['NAXIS1'];N=h['NAXIS2']
    assert H['TICID']==HIP and H['SECTOR']==sec and h['BJDREFI']==2457000 and h['TIMESYS']=='TDB'
    last=loc+((size*N+2879)//2880)*2880
    b=block(last,state['size'])
    tail=fits.PrimaryHDU().header.tostring().encode()+b
    with fits.open(io.BytesIO(tail)) as hd:
        wh=hd[1].header;mask=(hd[1].data&2)>0
        assert fitscheck(hd[1],tail) and mask.sum()>0
    with np.load(P/f's{sec:04d}_fast.npz') as a:orig={k:a[k] for k in a.files}
    t=orig['TIME'];assert len(t)==N
    select=np.zeros(N,bool)
    for label in ('long','b','c'):
        for cy,mid in tcenters(sec,label):
            select|=abs(t-mid)<(1.05 if label=='long' else .55)
    where=np.flatnonzero(select)
    chunks=np.split(where,np.where(np.diff(where)>600)[0]+1)
    keys=['TIME','QUALITY','CADENCENO','POS_CORR1','POS_CORR2','FLUX','FLUX_ERR','FLUX_BKG']
    vals={k:[] for k in keys}
    for inds in chunks:
        i,j=int(inds[0]),int(inds[-1]+1)
        x=block(loc+i*size,loc+j*size)
        h1=h.copy();h1['NAXIS2']=j-i
        for k in ('CHECKSUM','DATASUM'):
            if k in h1:del h1[k]
        tab=fits.BinTableHDU.fromstring(h1.tostring().encode()+x+b'\0'*((-len(x))%2880)).data
        assert np.array_equal(tab['CADENCENO'],orig['CADENCENO'][i:j])
        assert np.nanmax(abs(tab['TIME']-t[i:j]))<2.e-7
        for k in keys:vals[k].append(np.array(tab[k]))
        print(sec,'rows',i,j,'nonfinite',np.sum(~np.isfinite(tab['TIME'])),flush=True)
    vals={k:np.concatenate(q) for k,q in vals.items()}
    cd=vals['CADENCENO'];ind=np.searchsorted(orig['CADENCENO'],cd)
    assert np.array_equal(cd,orig['CADENCENO'][ind])
    vals['light_q']=orig['QUALITY'][ind]
    vals['light_sap']=orig['SAP_FLUX'][ind]
    vals['light_pdc']=orig['PDCSAP_FLUX'][ind]
    vals['mask']=mask
    vals['header']=wh.tostring()
    state.update(ranges=ranges,rows=int(len(cd)),qlc_tp_differ=int(np.sum(vals['light_q']!=vals['QUALITY'])))
    z=io.BytesIO();np.savez_compressed(z,**vals)
    state['extract_sha256']=sha(z.getvalue());save(fn,z.getvalue())
    save(fn.with_suffix('.json'),json.dumps(state,indent=1).encode())
    print(sec,state['rows'],state['qlc_tp_differ'],len(z.getvalue()),flush=True)
    return fn
def pix(sec):
    with np.load(fetch_windows(sec)) as h:tab={k:h[k] for k in h.files}
    return tab['FLUX'],tab,tab['mask'],fits.Header.fromstring(str(tab['header']))
if __name__=='__main__':
    for s in (97,107,108):fetch_windows(s)

