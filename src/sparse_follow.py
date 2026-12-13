"""Check historical data and prior art for local-slope search peaks."""
from lightcurves import *
from prepare import delta
from scipy.optimize import least_squares
LOC=Path('data/sparse')
def exofop(tic):
    buf=document('https://exofop.ipac.caltech.edu/tess/target.php?id='+str(tic)+'&json',Path(f'ref/tic{tic}.json'),lambda b:b'"basic_info"' in b)
    return json.loads(buf)
def qlp(tic,sec):
    tag=f's{sec:04d}'
    tid=f'{tic:016d}'
    path='https://archive.stsci.edu/hlsps/qlp/'+tag+'/'+('/'.join(tid[i:i+4] for i in range(0,16,4)))+'/'
    url=path+f'hlsp_qlp_tess_ffi_{tag}-{tid}_tess_v01_llc.fits'
    p=LOC/str(tic)/f'qlp-{tag}.fits'
    buf=document(url,p,lambda a:a[:6]==b'SIMPLE')
    with fits.open(p,memmap=False) as h:
        assert int(h[0].header['TICID'])==tic and int(h[0].header['SECTOR'])==sec
        assert all(fitscheck(a,buf) for a in h if 'CHECKSUM' in a.header)
        a=h[1].data
        return {i:a[i].astype('d') for i in a.names}
def local(tic,sec):
    with np.load(cache(tic,sec)) as h:
        return {i:h[i].astype('d') for i in h.files}
def get(tic):
    e=exofop(tic)
    print(tic,e['basic_info']['star_names'][:110],list(e)[:17])
if __name__=='__main__':
    import sys
    if sys.argv[1]=='exo':
        print(parallel(get,map(int,sys.argv[2:]),2))
    if sys.argv[1]=='qlp':
        for z in sys.argv[2:]:
            tic,sec=map(int,z.split(':'))
            dat=qlp(tic,sec)
            print(tic,sec,list(dat)[:15])
