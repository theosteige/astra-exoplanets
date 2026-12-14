"""Bind projected inputs, guard records, literature checks and exact TGLC requests."""
from uf_synth import *
from uf_apply import run
from uf_model import make
import uf_ids
def lock():
    if LOCK.exists()or DATA.exists()or (Q/'screen').exists():raise FileExistsError('sealed')
    jobs=requests_only()
    if len(jobs)!=26 or sum(q['role']=='D'for q in jobs)!=20:raise ValueError('requests')
    check=read(Q/'review.csv')
    if {int(t['tic'])for t in check}!=set(PLAN):raise ValueError('identifiers')
    for t in check:
        root=Q/'public'/t['tic'];p=root/'exofop.json'
        if dig(p)!=json.loads((root/'exofop.json.origin').read_bytes())['sha256']:raise ValueError('FOP hash')
        if any(int(t[k])for k in ['planets','files','toi','ctoi'])or t['labels']!='TIC v8.2'or t['matched']!='True':raise ValueError('FOP content')
    if any(json.loads((Q/'supplement.json').read_bytes())['hits'].values()):raise ValueError('literature')
    for r in read(Q/'guard.csv'):
        if int(r['exact'])or num(r['nearest'])<=400.:raise ValueError('guard')
    if len(make())!=845:raise ValueError('prior selection')
    paths={Path('UF_PLAN.md'),Path('nv_base.py'),Path('nv_roster.py'),Path('prior_art.py'),Path('redcounts/incremental.csv'),Path('latecool/public.json')}
    paths.update(Path.cwd().glob('uf_*.py'))
    paths.update(p for p in Q.rglob('*')if p.is_file()and not p.name.startswith('.'))
    paths.update(Path('gaiaultra')/name for name in ['tess.csv.gz','geo_visits.csv.gz','geo_stars.csv.gz','assigned.json','assigned.csv.gz','directions.csv.gz','sources.csv','geometry.json'])
    paths=sorted(set(p.resolve().relative_to(Path.cwd())for p in paths))
    for p in paths:
        if p.is_symlink()or p.suffix in ('.fits','.npz')or (p.suffix!='.gz'and (b'/Use'+b'rs/')in p.read_bytes()):raise ValueError('portability '+str(p))
    integrity={str(p):dig(p)for p in paths}
    ex=fake()
    if not ex['mirror']or ex['rank']!=1:raise ValueError('signed')
    z=dict(utc=now(),scope='20 UCD TGLC D and six spent control fits only',requests=jobs,synthetic=ex,fields=KEYS, 
        reserved={k:v[-1]for k,v in PLAN.items()},files=integrity)
    jwrite(LOCK,z);digest=dig(LOCK)
    print(digest,len(paths),len(verify(digest)),sum(f.stat().st_size for f in paths))
if __name__=='__main__':lock()
