"""Time-only inventory manifest, prepared before new calendar access."""
from jr_dates import *
def freeze():
    if LOCK.exists()or OUT.exists():raise ValueError('sealed')
    import jr_guard,jr_lit,jr_more,jr_more_counts,jr_dict,jr_public,jr_screen
    for k,h in GUARDS.items():
        if dig(Path('..')/k)!=h:raise ValueError(k)
    if dig(Path('../k2/tmp/deep/directions.csv'))!='2d9ed5be9a9b3e870da6ddb27bdf7fb19674c6a5d59b7189a4cc8147adfe1208':raise ValueError('K2')
    if len(read(J/'guard.csv'))!=174 or len(read(J/'history.csv.gz'))!=856:raise ValueError('rosters')
    if dig(J/'stars.csv')!='491513430075294fea53a061f2db8b750701f92fda56561165f014fb5d3ead18':raise ValueError('static')
    a=[x for x in read('spirou/allocation.csv.gz')if x['star']=='GJ4274']
    if Counter(r['decision']for r in a)!={'D':237,'R':200,'X':96}:raise ValueError('SP')
    for k in ('rv','bl','dtemp'):
        if not {'BJD','recno'}<={s['key']for s in read(J/'dictionary.csv')if s['path']==REF+k}:raise ValueError('schema')
    files={Path(s)for s in ('JR_TIME.md','SP_PLAN.md','SP_TIME.md','SP.md','innerhosts/tce.csv','spirou/time_lock.json','spirou/allocation.json','spirou/allocation.csv.gz','spirou/groups.csv','spirou/epochs/previous.csv.gz','spirou/epochs/previous.json','spirou/epochs/s05.csv.gz','spirou/epochs/s05.json','spirou/allocation_counts.csv','spirou/discovery_data/receipt.json','spirou/controls.csv.gz','spirou/public/dr4.csv.gz','spirou/public/dr4.json','spirou/public/simbad_h.csv.gz','spirou/public/simbad_h.json','spirou/public/simrefs.csv.gz','spjoint/time_lock.json','spjoint/resume.json','spjoint/calendar.csv','joint1151/allocation.json','spirou/guard.csv','sporeshwo/stars.csv')}
    for p in Path('spjoint/epochs').glob('m??.*'):files.add(p)
    files.update(f for f in J.rglob('*')if f.is_file())
    files.update(Path('.').glob('jr_*.py'))
    for mod in list(sys.modules.values()):
        path=getattr(mod,'__file__',None)
        if path and Path(path).resolve().parent==Path.cwd()and Path(path).suffix=='.py':files.add(Path(path).resolve().relative_to(Path.cwd()))
    for f in files:
        if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('scope '+str(f))
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('personal path '+str(f))
    jwrite(LOCK,dict(utc=now(),scope='GJ 4274 time and identity only, no science.',selectors=proposals(),files={str(f):dig(f)for f in sorted(files)}))
    verify(dig(LOCK));print(dig(LOCK),sum(f.stat().st_size for f in files))
if __name__=='__main__':freeze()
