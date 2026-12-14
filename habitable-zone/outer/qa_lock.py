"""Freeze historical identity queries for the Gl 725 pair."""
from qa_dates import *
def lock():
    if TL.exists()or CAL.exists():raise ValueError('existing stage')
    import qa_static,qa_component
    ps={Path('QA_TIME.md'),Path('spirou/gcns.csv'),Path('spirou/guard.csv'),Path('spirou/prior_positions.csv'),OLD,Path('joint1151/qr_manifest.json'),Path('joint1151/allocation.json')}
    ps.update(Path('.').glob('qa_*.py'))
    ps.update(f for f in QA.rglob('*')if f.is_file() and not f.name.startswith('.'))
    ps.update(Path('quiet')/k for k in ['parts.csv','hosts.csv','historical.csv.gz','reaudit.json','guard.csv','dates/q05.csv','dates/q05.json','discovery/q05.json','public/claims.json','public/reports.json'])
    ps.update(Path('spjoint')/k for k in ['calendar.csv','stars.csv','counts.csv','historical.csv'])
    ps.update(Path('joint1151')/k for k in ['potential.csv','withheld.csv','precheck.json'])
    for m in list(sys.modules.values()):
        fn=getattr(m,'__file__',None)
        if not fn:continue
        p=Path(fn).resolve()
        if p.parent==Path.cwd()and p.suffix=='.py':ps.add(p.relative_to(Path.cwd()))
    for f in sorted(ps):
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or (f.suffix!='.gz'and b'/Us'+b'ers/'in f.read_bytes()):raise ValueError('private file '+str(f))
    info=dict(utc=now(),scope='Prior 643 SPIRou product metadata and paired DR1 object labels/dates only. No measurements.',requests=requests_only(),files={str(k):dig(k)for k in sorted(ps)})
    jwrite(TL,info);v=allowed(dig(TL));print(dig(TL),len(ps),sum(p.stat().st_size for p in ps),len(v['cadc']),sum(len(x['keys'])for x in v['cadc']))
if __name__=='__main__':lock()
