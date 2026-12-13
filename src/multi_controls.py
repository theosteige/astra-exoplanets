"""Bin original target pixels in six-minute blocks for control measurements.
Use only complete quality-zero groups, with native observations retained for
primary fits in data/focused. No weighting by the value of the flux.
"""
from focus_pixels import *
from multi_series import A,B,G,J,star
CONTROL=Path('data/focused/controls');CONTROL.mkdir(exist_ok=True)
def get_cal(t,s,n=3):
    file=CONTROL/f'{t}_{s}.npz'
    if file.exists():return
    guard()
    meta=header(t,s)
    name=meta['file'].replace('_lc.fits','_tp.fits')
    for url in links(t,s,name):
        try:
            r=ses().get(url,timeout=(15,140));r.raise_for_status()
            buf=r.content
            if buf.startswith(b'SIMPLE'):break
        except Exception:continue
    else:raise RuntimeError((t,s))
    p=sub(t,s,'tp')
    if p.exists():
        assert sha(buf)==json.loads(p.with_suffix('.json').read_bytes())['archive_sha256']
    with fits.open(io.BytesIO(buf),memmap=False) as h:
        a=h[1].data;M=h[0].header;E=h[1].header
        assert M['SECTOR']==s and E['BJDREFI']==2457000 and E['TIMESYS']=='TDB' and M['TICID']==t
        assert all(fitscheck(v,buf)for v in h if 'CHECKSUM'in v.header)
        size=len(a)//n*n
        idx=np.arange(size).reshape(-1,n)
        ok=(a['QUALITY'][idx]==0).all(1)&np.all(np.isfinite(a['TIME'][idx]),axis=1)
        ok&=(np.ptp(a['TIME'][idx],axis=1)<n*E['TIMEDEL'])
        i=idx[ok]
        w={k:np.mean(a[k][i],axis=1)for k in ('TIME','POS_CORR1','POS_CORR2','FLUX')}
        w['FLUX_ERR']=np.sqrt(np.sum(a['FLUX_ERR'][i]**2,axis=1))/n
        w['bkg']=np.nanmedian(a['FLUX_BKG'][i],axis=(1,2,3))
        w['exp']=E['TIMEDEL']*n
        w['mask']=np.array(h[2].data)
    b=io.BytesIO();np.savez_compressed(b,**w)
    stamp=dict(tic=t,s=s,url=url,name=name,time=time.time(),sha256=sha(buf),size=len(buf),n=n,nt=len(i),sha_npz=sha(b.getvalue()))
    save(file.with_suffix('.json'),json.dumps(stamp,indent=1).encode());save(file,b.getvalue())
    print('cal',t,s,len(i),len(b.getvalue())//1024,flush=True)
def jobs():
    for t in [A,B,J,G]:
        for s in star(t).secs:
            if sub(t,s,'tp').exists():yield t,s
if __name__=='__main__':
    print(parallel(lambda v:get_cal(*v),list(jobs()),2))
