"""Bind exact optical selection, calendar, diagnostics and earlier spent control receipts."""
from dt_search import *
def lock():
    if ALLOC.exists()or SCI.exists()or RESULT.exists():raise ValueError('sealed')
    import dt_sim,dt_bracket,dt_literature,dt_refcheck,dt_remnant,jv_fit
    sel=selection()
    if sel!=json.loads(PRE.read_bytes())['projection']:raise ValueError('identity mismatch')
    for x,h in GUARDS.items():
        if dig(ROOT/x)!=h:raise ValueError('old split')
    files={Path(k)for k in json.loads(LOCK.read_bytes())['files']}|{LOCK,Path('DT_PLAN.md'),Path('g687/nightly.csv.gz'),Path('g687/extract.json'),Path('g687/scope.json'),Path('joint1151/sanitized/headers.jsonl.gz'),Path('joint1151/sanitized/ids.csv.gz'),Path('joint1151/sanitized/receipt.json')}
    files.update(f for f in U.rglob('*')if f.is_file()and f.suffix!='.log')
    files.update(Path('.').glob('dt_*.py'))
    for mod in list(sys.modules.values()):
        f=getattr(mod,'__file__',None)
        if f and Path(f).resolve().parent==Path.cwd()and Path(f).suffix=='.py':files.add(Path(f).resolve().relative_to(Path.cwd()))
    for f in files:
        if not f.is_file()or f.is_symlink()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('outside')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b or b'AccessKe'+b'yId='in b:raise ValueError('local or ephemeral '+str(f))
    jwrite(ALLOC,dict(utc=now(),parent=CODE,scope='Gl 445 historical optical D only plus older controls. No SPIRou measurements on this star. No late CLS.',files={str(f):dig(f)for f in sorted(files)},projection=sel))
    print(dig(ALLOC),sum(f.stat().st_size for f in files));approved(dig(ALLOC))
if __name__=='__main__':lock()
