"""Freeze all data-role decisions, physical controls, searches and nulls before any new spectrum."""
from jr_search import *
def freeze():
    if any(z.exists()for z in [ALLOC,PRE,OBS,CONFIRM,RESULT]):raise ValueError('locked')
    import jr_confirm
    old=json.loads(LOCK.read_bytes());main_calendar()
    req=plan()
    synthetic_fit=compute(synthetic(),rep=79)
    if abs(synthetic_fit['selection'][0]['primary_P']-24.675)>.06:raise ValueError('test')
    files={Path(k)for k in old['files']}|{LOCK,Path('JR_PLAN.md')}
    for p in ['joint1151/potential.csv','joint1151/D_results/controls.csv','spirou/headers.jsonl.gz','spirou/stars.csv','spirou/public/models.csv.gz','spirou/public/models.json']:
        files.add(Path(p))
    files.update(f for f in J.rglob('*')if f.is_file())
    files.update(Path('.').glob('jr_*.py'))
    for mod in list(sys.modules.values()):
        path=getattr(mod,'__file__',None)
        if path and Path(path).resolve().parent==Path.cwd()and Path(path).suffix=='.py':files.add(Path(path).resolve().relative_to(Path.cwd()))
    for p in files:
        if p.is_symlink()or not p.is_file()or not p.resolve().is_relative_to(Path.cwd()):raise ValueError(str(p))
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('personal paths '+str(p))
    jwrite(ALLOC,dict(utc=now(),scope='JR publication split, identity preflight only until second release. Original SP reserve sealed.',requests=req,files={str(f):dig(f)for f in sorted(files)}))
    print(len(files),dig(ALLOC),sum(f.stat().st_size for f in files));verify_plan(dig(ALLOC))
def main_calendar():
    from jr_calendar import main
    main()
if __name__=='__main__':freeze()
