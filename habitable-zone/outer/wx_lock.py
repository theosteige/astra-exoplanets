"""Freeze all test, calibration and negative choices before any UVES measurements."""
from wx_score import *
def seal():
    if FZ.exists()or API.exists():raise FileExistsError
    if raw(W/'artificial.json')['script']!=dig(Path('wx_score.py')):raise ValueError('simulation')
    d=raw(REG)
    files={Path(x)for x in d['files']}|{REG,Path('uv_replay.py'),Path('UV.md'),Path('WX_PLAN.md')}
    files.update(q for q in UV.rglob('*')if q.is_file()and q.suffix in ('.csv','.gz','.json','.log'))
    files.update(Path('.').glob('wx_*.py'));files.update(q for q in W.rglob('*')if q.is_file())
    p=read(W/'records.csv.gz')
    if len(p)!=367 or len(set((q['id'],q['recno'])for q in p))!=264:raise ValueError('count')
    if any(q['id']not in (CAL,WOLF)for q in p):raise ValueError('star')
    plan=requests_plan()
    jwrite(FZ,dict(utc=now(),parent=DISC,requests=plan,choices=raw(W/'models.json'),role='Post-screen exploratory forecasts only, 25.905 and 51.877 days at Wolf 918 plus D-derived GJ 433 b calibration. First release permits preflight only. The separate 264-row velocity test requires a subsequent explicit clearance after range verification. All other UVES results remain sealed.',files={str(p):dig(p)for p in sorted(files)}))
    print(dig(FZ),len(files),len(check(dig(FZ))['requests']),sum(p.stat().st_size for p in files))
if __name__=='__main__':seal()
