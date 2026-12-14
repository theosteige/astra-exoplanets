"""Build OP allocation, including observed calendar and independent preflight requirement."""
from op_run import *
def freeze():
    if any(v.exists()for v in [PRE,ALLOC,OBS,CONF,RESULT]):raise ValueError('previous source')
    import op_rehearsal
    q=plan()
    v=read(CAL/'bins.csv')
    if [{k:str(w)for k,w in z.items()}for z in q['night_bins']]!=v:raise ValueError('day grouping')
    if dig(LOCK)!=CODE:raise ValueError('prior')
    if any(dig(Path('..')/k)!=h for k,h in GUARDS.items()):raise ValueError('guard')
    files={Path(k)for k in json.loads(LOCK.read_bytes())['files']}
    files.update([Path('OP_PLAN.md'),Path('g687/nightly.csv.gz'),REUSE])
    for name in ['claims.json','public/models.csv.gz','public/models.json','public/166646191/metadata.json','public/353969903/metadata.json','adapter/peaks.csv']:
        files.add(N/name)
    files.update(p for p in A.rglob('*')if p.is_file()and p.suffix!='.log')
    files.update(Path('.').glob('op_*.py'))
    for mod in list(sys.modules.values()):
        p=getattr(mod,'__file__',None)
        if p and Path(p).resolve().parent==Path.cwd()and Path(p).suffix=='.py':files.add(Path(p).resolve().relative_to(Path.cwd()))
    for f in files:
        if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('file '+str(f))
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('path '+str(f))
    jwrite(ALLOC,dict(utc=now(),scope='GJ 411 preflight only. Discovery requires further verified seal.',requests=q,files={str(f):dig(f)for f in sorted(files)}))
    check_plan(dig(ALLOC));print(dig(ALLOC),sum(f.stat().st_size for f in files))
if __name__=='__main__':freeze()
