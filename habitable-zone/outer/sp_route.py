"""Register the public location adapter without reading a measurement."""
from sp_canonical import *
if __name__=='__main__':
    if ROUTE.exists()or OUT2.exists():raise FileExistsError
    fs={Path(x)for x in raw(SEAL)['files']}|{Path('sp_route.py'),Path('sp_canonical.py'),SEAL,FAILED}
    jwrite(ROUTE,dict(utc=now(),allocation=LOCK,files={str(p):dig(p)for p in sorted(fs)},access='All six original calls were HTTP 301 with no header. Retry the exact original discovery sweep, following only public HTTPS CADC or CADC regional CANFAR redirects on the identical URI path. No other products. Retain all role restrictions.',observed='https://cadc-west-01.canfar.net/raven/files/cadc:CFHT/2540026v.fits'))
    print(dig(ROUTE),len(fs),len(test_scope(dig(ROUTE))))
