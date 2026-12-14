"""Export only frozen inputs, compressed public-header projections and replay code."""
from jv_audit import *
import shutil
def package():
    q,_=approved(LOCK)
    p=Path('jv_release');p.mkdir(exist_ok=True)
    init=json.loads(AUTH.read_bytes())
    files={Path(k):Path(k)for k in init['files']}
    for f in [AUTH,*Path('.').glob('jv_*.py')]:files[f]=f
    for name in ['DR1.csv','DR1.json','RoboAO.json','RoboAO.txt']:files[OBS/name]=OBS/name
    for name in ['headers.jsonl.gz','ids.csv.gz','receipt.json']:files[OBS/name]=JV/'sanitized'/name
    for f in [Path('JV_RESULTS.md'),JV/'replay.log',*sorted((JV/'D_results').glob('*.csv'))]:
        if f.is_file():files[f]=f
    for d,src in sorted(files.items()):
        if not src.resolve().is_relative_to(Path.cwd())or src.is_symlink():raise ValueError(src)
        if d.suffix!='.gz' and (b'/Us'+b'ers/'in src.read_bytes()or b'/mi'+b'noc/'in src.read_bytes()and d.name!='jv_redact.py'):raise ValueError('private path '+str(src))
        dest=p/d
        if not dest.resolve().is_relative_to(p.resolve())or dest.is_symlink():raise ValueError('destination')
        dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,dest)
    names=sorted(files)
    m=dict(allocation=LOCK,release='e013005fb73eb2de4d28deb3bb20959e37b503ca',private_verification_utc='2026-12-14 08:47:12 UTC',
           contents='GJ 1151 discovery and GJ 436 calibration only. Contains no q02 measurements, signed download locations, secrets or temporary storage grants.',
           files={str(f):dig(p/f)for f in names})
    jwrite(p/'jv_manifest.json',m)
    print('Release',dig(p/'jv_manifest.json'),len(files),sum((p/f).stat().st_size for f in names))
if __name__=='__main__':package()
