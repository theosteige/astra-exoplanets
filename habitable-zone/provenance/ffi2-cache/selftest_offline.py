"""Synthetic FITS only. Compare the unpacking with the original campaign parser."""
from pathlib import Path
import io,sys,platform,zlib
from types import SimpleNamespace
from reconstruct import parse,sha,fits,np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from acquisition import parse_tglc,parse_tars
def exercise():
    if not __debug__:raise RuntimeError('Assertions required')
    print('Test uses synthetic FITS, no archival input.')
    print('Python',platform.python_version(),'NumPy',np.__version__,'zlib',zlib.ZLIB_RUNTIME_VERSION,'Astropy',__import__('astropy').__version__)
    rng=np.random.default_rng(53021);n=192
    sky=SimpleNamespace(ra=40.,dec=10.)
    t=2000+np.arange(n)/144.;p=rng.normal(1.,.008,n).astype('f4');p[0]=np.nan
    a=rng.normal(1.,.010,n).astype('f4');a[22]=np.nan
    left=np.arange(n)%3;right=np.arange(n)%4
    new={};old={}
    for s,role in [(32,'D'),(71,'T')]:
        h=fits.PrimaryHDU()
        for k,v in dict(TICID=101,GAIADR3=10001,SECTOR=s,CAMERA=1,CCD=2,RA_TARG=40.,DEC_TARG=10.,RA_OBJ=40.,DEC_OBJ=10.).items():h.header[k]=v
        columns=[('time','D',t)]
        if role=='D':columns+=[('cal_aper_flux','E',a),('cal_psf_flux','E',p),('TESS_flags','J',left),('TGLC_flags','J',right)]
        else:columns+=[('flux','E',p)]
        table=fits.BinTableHDU.from_columns([fits.Column(name=k,format=d,array=x)for k,d,x in columns])
        table.header['TIMESYS']='TDB';table.header['BJDREFI']=2457000
        b=io.BytesIO();fits.HDUList([h,table]).writeto(b)
        raw=b.getvalue()
        m=dict(g='10001',tic='101',sec=str(s),role=role,cam='1',ccd='2',url='',sha256=sha(raw),bytes=len(raw),rows=n)
        val=parse(raw,m)
        ref=parse_tglc(raw,10001,s,1,2,sky)[0]if role=='D'else parse_tars(raw,10001,s,1,2,101,40.,10.)[0]
        assert val.dtype==ref.dtype and val.tobytes()==ref.tobytes()
        new[str(s)]=val;old[str(s)]=ref
        for field,x in [('cam',9),('rows',n+1),('sha256','0'*64),('role','R')]:
            try:parse(raw,{**m,field:x})
            except ValueError:continue
            raise AssertionError(field)
        print(role,'matches original and rejects wrong detector, cadence count, digest and role')
    b,c=io.BytesIO(),io.BytesIO();np.savez_compressed(b,**new);np.savez_compressed(c,**old)
    assert b.getvalue()==c.getvalue()
    print('Identical synthetic two-visit NPZ',sha(c.getvalue()))
if __name__=='__main__':exercise()
