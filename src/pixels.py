"""Fetch and verify TESS target pixel data for high-priority subjects."""
from lightcurves import *
TP=Path('data/tpf')
def grab(arg):
    tic,sector=arg
    h=json.load(open(cache(tic,sector).with_suffix('.json')))
    name=h['file'].replace('_lc.fits','_tp.fits')
    dest=TP/str(tic)/f'{sector:03d}.fits'
    for url in links(tic,sector,name):
        try:
            buf=document(url,dest,lambda x:x.startswith(b'SIMPLE') and len(x)%2880==0)
            break
        except Exception as exc:print(tic,sector,str(exc)[:92])
    else:raise ValueError(arg)
    with fits.open(dest,memmap=True) as z:
        assert z[0].header['TICID']==tic and z[0].header['SECTOR']==sector
        assert all(fitscheck(v,buf) for v in z if 'CHECKSUM' in v.header)
        assert z[1].header['BJDREFI']==2457000 and z[1].header['TIMESYS']=='TDB'
        print(tic,sector,z[1].data['FLUX'].shape,len(buf),flush=True)
        header='\n'.join(str(v.header.tostring(sep='\n')) for v in z)
        save(dest.with_suffix('.txt'),header.encode())
    return dest
if __name__=='__main__':
    tic=int(sys.argv[1])
    sectors=[int(k) for k in sys.argv[2:]] or [int(k.stem) for k in sorted((CURVE/str(tic)).glob('*.json'))]
    print(parallel(grab,[(tic,s) for s in sectors],2))
