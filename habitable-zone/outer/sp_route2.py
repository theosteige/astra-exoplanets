from sp_storage import *
if __name__=='__main__':
    if STORE.exists()or OUT3.exists():raise FileExistsError
    fs={Path(x)for x in raw(ROUTE)['files']}|{Path('sp_route2.py'),Path('sp_storage.py'),ROUTE,SECOND}
    uri='cadc:CFHT/2540026v.fits'
    assert identical(uri,RAVEN+uri)and identical(uri,'https://ws-uv.canfar.net/minoc/files/public/'+uri)
    assert not identical(uri,'https://ws-uv.canfar.net/minoc/files/public/'+uri.replace('2540026','2540027'))
    jwrite(STORE,dict(utc=now(),previous=PREV_ROUTE,files={str(p):dig(p)for p in sorted(fs)},access='Six 301s and six subsequent 303s returned no FITS. Permit only archive-directed public HTTPS CADC/CANFAR regional or Minoc storage locations with exactly unchanged registered terminal cadc:CFHT/<odometer>v.fits, no query or credentials. Same 2407 discovery products only. No other source.'))
    print(dig(STORE),len(fs),len(authorized_storage(dig(STORE))))
