"""Lock the timing projections and associated static metadata. No target dates or measurements."""
from hw_dates import *
def freeze():
    if LOCK.exists()or DATES.exists():raise ValueError('protected')
    import hw_public,hw_guard,hw_eso_retry,ma_schema,ma_readme,ma_retry,ma_sensitivity,hw_readme
    if dig(Path('../k2/tmp/deep/directions.csv'))!='2d9ed5be9a9b3e870da6ddb27bdf7fb19674c6a5d59b7189a4cc8147adfe1208':raise ValueError('K2')
    for k,h in GUARDS.items():
        if dig(Path('..')/k)!=h:raise ValueError(k)
    if len(read(HW/'guard.csv'))!=170 or len(read(HW/'history.csv.gz'))!=856:raise ValueError('guards')
    if [r['hd']for r in read(HW/'priority.csv')]!=['136352']:raise ValueError('scope')
    act=Counter({r['instrument_name']:int(r['n'])for r in read(HW/'eso_counts.csv')})
    if act!={'ESPRESSO':2,'HARPS':831,'NIRPS':220}:raise ValueError('ESO')
    if not {z['key']for z in read(HW/'columns.csv')if z['table']=='table5'}>={'recno','HD','BJD','Inst','BibCode'}:raise ValueError('columns')
    files={Path(k)for k in ('HW_TIME.md','MA.md','kpf/hosts.csv','kpf/aliases/k01_tic.csv')}
    for d in [HW,Path('maunder')]:
        files.update(f for f in d.rglob('*')if f.is_file()and f.suffix in ('.csv','.gz','.json','.txt','.md','.log','.origin'))
    for pat in ['hw_*.py','ma_*.py']:files.update(Path('.').glob(pat))
    for mod in list(sys.modules.values()):
        path=getattr(mod,'__file__',None)
        if path and Path(path).resolve().parent==Path.cwd()and Path(path).suffix=='.py':files.add(Path(path).resolve().relative_to(Path.cwd()))
    for f in files:
        if f.is_symlink()or not f.is_file()or not f.resolve().is_relative_to(Path.cwd()):raise ValueError('scope')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('personal path '+str(f))
    jwrite(LOCK,dict(utc=now(),scope='HD 136352 identity and calendar projections. No science.',selectors=selectors(),files={str(f):dig(f)for f in sorted(files)}))
    verify(dig(LOCK));print(dig(LOCK),sum(f.stat().st_size for f in files))
if __name__=='__main__':freeze()
