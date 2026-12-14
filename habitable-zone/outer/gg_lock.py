"""Bind guards and solely the allowed, explicit identifier and timestamp projections."""
from gg_dates import *
import gg_guard,gg_aux,gg_prior,gg_k2,gg_public,gp_calendar
def seal():
    if LOCK.exists()or D.exists():raise ValueError('advanced')
    if any(dig(Path('..')/p)!=h for p,h in GUARDS.items()):raise ValueError('external')
    if [len(read(U/k))for k in ('guard.csv','history.csv.gz','hits.csv')]!=[185,856,11]:raise ValueError('guard coverage')
    if any(int(r['identity'])or num(r['minimum'])<=400. for r in read(U/'last.csv')):raise ValueError('late')
    if dig(U/'exofop.json')!=json.loads((U/'raw_metadata.json').read_bytes())['sha256']:raise ValueError('ExoFOP')
    paths={Path(v) for v in ('GG_TIME.md','outerrv/ps.csv.gz','outerrv/hosts.csv','outerrv/orbits.csv','gaps/time_lock.json','gaps/allocation.json','gaps/dates/labels.csv.gz','gaps/dates/labels.json','gaps/dates/times.csv.gz','gaps/dates/times.json','gaps/calendar/records.csv.gz','gaps/dictionary.csv','gaps/fields.jsonl','north/parts.csv','quiet/parts.csv','xm/final_roles.csv.gz','joint1151/withheld.csv','yields/masks/schedule.csv.gz')}
    paths.update(x for x in U.rglob('*')if x.is_file()and x.suffix!='.log')
    paths.update(Path('.').glob('gg_*.py'))
    for w in list(sys.modules.values()):
        p=getattr(w,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':paths.add(Path(p).resolve().relative_to(Path.cwd()))
    for p in paths:
        if p.is_symlink()or not p.is_file()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError('file '+str(p))
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('identity '+str(p))
    jwrite(LOCK,dict(utc=now(),protection='GJ 649 and other-star timing guards only. No science in any entry.',scope=plan(),files={str(p):dig(p)for p in sorted(paths)}))
    verify(dig(LOCK));print(dig(LOCK),len(paths),sum(p.stat().st_size for p in paths))
if __name__=='__main__':seal()
