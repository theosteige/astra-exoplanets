"""Create the fixed selector manifest. No observation access."""
from xm_dates import *
import sys
def create():
    if TL.exists() or CAL.exists():raise ValueError('sealed')
    import xm_prior,xm_flag,xm_history,xm_supp,xm_counts,xm_archive,xm_targets
    paths={Path('XM_TIME.md'),Path('north/viz.csv'),Path('quiet/parts.csv'),Path('north/parts.csv'),Path('joint725/dr.csv'),Path('joint1151/withheld.csv'),Path('quiet/historical.csv.gz')}
    paths.update(f for f in XM.rglob('*')if f.is_file() and not f.name.startswith('.'))
    paths.update(Path('.').glob('xm_*.py'))
    for m in list(sys.modules.values()):
        fn=getattr(m,'__file__',None)
        if not fn:continue
        p=Path(fn).resolve()
        if p.parent==Path.cwd()and p.suffix=='.py':paths.add(p.relative_to(Path.cwd()))
    for f in paths:
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or(f.suffix!='.gz'and b'/Us'+b'ers/'in f.read_bytes()):raise ValueError('file '+str(f))
    desc={z['path']:z for z in map(json.loads,(XM/'schema.jsonl').read_text().splitlines())}
    extra=json.loads((XM/'gliese12.json').read_bytes());desc[extra['path']]=extra
    totals={d['path']:int(d['n'])for d in read(XM/'catalogs.csv')+read('north/viz.csv')}
    for r in requests_only()['public']:
        name=r['params']['-source']
        if totals[name]!=r['expected'] or set(r['params']['-out'].split(','))-{t['field']for t in desc[name]['fields']}:raise ValueError('identity')
    jwrite(TL,dict(utc=now(),scope='Published catalog dates and instrument labels, previous date/identity overlap only. No velocity fields, quality flags or indicators.',requests=requests_only(),files={str(p):dig(p)for p in sorted(paths)}))
    print(dig(TL),len(paths),sum(p.stat().st_size for p in paths))
    q=auth(dig(TL));print([len(v)for v in q.values()])
if __name__=='__main__':create()
