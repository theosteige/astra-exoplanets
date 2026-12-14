"""Bind calendar and provenance checks for RO before any newly authorized times."""
from ro_dates import *
import ro_guard,ro_catalog,ro_prior,ro_public
def freeze():
    if LOCK.exists()or DATES.exists()or (RO/'allocation.json').exists():raise ValueError('sealed')
    if any(dig(Path('..')/p)!=h for p,h in GUARDS.items()):raise ValueError('external')
    if [len(read(RO/name))for name in ('guard.csv','history.csv.gz','hits.csv')]!=[188,856,37]:raise ValueError('coverage')
    if any(int(r['identity'])or num(r['minimum'])<=400. for r in read(RO/'last.csv')):raise ValueError('late')
    if any(dig(f/'exofop.json')!=json.loads((f/'raw_metadata.json').read_bytes())['sha256']for f in RO.glob('id*')):raise ValueError('metadata')
    paths={Path(p) for p in ('RO_TIME.md','quiet/time_lock.json','quiet/allocation.json','quiet/parts.csv','quiet/historical.csv.gz','quiet/historical_sources.csv','quiet/geometry.csv','quiet/tables.csv','quiet/defaults.csv.gz','quiet/schema.jsonl','gaps/time_lock.json','gaps/allocation.json','gaps/dates/labels.csv.gz','gaps/dates/labels.json','gaps/calendar/records.csv.gz','gaps/dictionary.csv','harpn649/allocation.json','harpn649/repair.json','harpn649/dates/guard_D.csv.gz','harpn649/dates/guard_D.json','harpn649/repair/exclusions.csv','harpn649/repair/valid.csv.gz','harpn649/repair/eight.csv','harpn649/repair/receipt.json','harpn649/calendar/hn.csv','north/parts.csv','xm/final_roles.csv.gz','joint1151/withheld.csv','yields/masks/schedule.csv.gz')}
    for key in ('q08','q09'):
        paths.update(QR/'dates'/(key+ext)for ext in ('.csv','.json'))
    paths.update(p for p in RO.rglob('*')if p.is_file()and p.suffix!='.log')
    paths.update(Path('.').glob('ro_*.py'))
    for w in list(sys.modules.values()):
        p=getattr(w,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':paths.add(Path(p).resolve().relative_to(Path.cwd()))
    for p in paths:
        if p.is_symlink()or not p.is_file()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('file '+str(p))
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('unportable '+str(p))
    jwrite(LOCK,dict(utc=now(),protection='Identifier and time audit only for the 13 named projections. Every measurement remains closed.',scope=plan(),files={str(p):dig(p)for p in sorted(paths)}))
    verify(dig(LOCK));print(dig(LOCK),len(paths),sum(p.stat().st_size for p in paths))
if __name__=='__main__':freeze()
