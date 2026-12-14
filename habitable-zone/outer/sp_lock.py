"""Seal only CADC identities and dates. Include exactly the authorized historical ID projections."""
from sp_time import *
def lock():
    protect()
    files={Path(x)for x in raw(C/'allocation.json')['files']if x.endswith('.py')}
    files.update(Path('.').glob('sp_*.py'));files.add(Path('SP_TIME.md'))
    files.update(x for x in SP.rglob('*')if x.is_file()and x.suffix in ('.csv','.gz','.json'))
    tasks=proposals()
    assert sum(z['n']for z in tasks)==4787
    jwrite(T,dict(utc=now(),selector=tasks,files={str(p):dig(p)for p in sorted(files)},project=EXPECTED,policy='Metadata only. Seven exact public CADC queries return 4787 expected archive records. Project previous SPIRou URI, source identity and BJD only from the exact 35-or-fewer listed files and URI-only from the earlier two-arm register. No archive product or header, no velocity fields, no other archive access or measurement.'))
    print(dig(T),len(files),sum(p.stat().st_size for p in files),len(allowed_t(dig(T))))
if __name__=='__main__':lock()
