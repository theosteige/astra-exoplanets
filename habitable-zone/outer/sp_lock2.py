"""Discovery-only lock. No calls to any endpoint."""
from sp_fetch import *
def run():
    if SEAL.exists():raise FileExistsError
    allowed_t(TLOCK);a=read(SP/'allocation.csv.gz');summarize(a)
    fs=set(Path(x)for x in raw(T)['files'])
    fs.update(Path('.').glob('sp_*.py'));fs.add(Path('SP_PLAN.md'))
    fs.update(f for f in SP.rglob('*')if f.is_file()and f.suffix in ['.gz','.csv','.json'])
    rows=[r['key']for r in a if r['decision']=='D']
    if len(rows)!=2407:raise ValueError('new size')
    jwrite(SEAL,dict(utc=now(),previous=TLOCK,keys=rows,fields=STRINGS+VALUES,files={str(f):dig(f)for f in sorted(fs)},
                      scope='Permit only public primary and first extension header projection of the 2407 exact D entries in allocation.csv.gz. Capture every eligible exposure using no more than two workers and bounded ranges. Prohibit reads on all 1506 R and 874 X entries and all other products. No new targets or substitutions.'))
    print(dig(SEAL),len(fs),len(approved(dig(SEAL))),sum(f.stat().st_size for f in fs))
if __name__=='__main__':run()
