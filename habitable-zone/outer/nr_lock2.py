"""Seal the restricted public reader and the exact globally separated D products."""
from nr_fetch import *
def freeze():
    if ALLOC.exists():raise FileExistsError
    allowed(DIGEST);order=eligible();assert len(order)==614
    files={Path(q)for q in raw(NT)['files']};files.add(NT);files.add(Path('NR_PLAN.md'))
    files.update(Path('.').glob('nr_*.py'));files.update(q for q in N.rglob('*')if q.is_file())
    counts=Counter(x['arm']for x in read(N/'allocation.csv.gz'));assert counts==dict(D=614,R=254,S=275)
    jwrite(ALLOC,dict(utc=now(),time=DIGEST,files={str(p):dig(p)for p in sorted(files)},role='Discovery only under NR_PLAN.md. Exact 614 ESO identities below, public bounded FITS header ranges only. No R products, SPIRou data, ancillary files or replacements.',limits=LIMITS,fields=[TEXT,NUM],counts=counts,order=[v['uid']for v in order]))
    print(dig(ALLOC),len(files),len(authorize(dig(ALLOC))),sum(x.stat().st_size for x in files))
if __name__=='__main__':freeze()
