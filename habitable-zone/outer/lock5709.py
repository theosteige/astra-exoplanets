"""Freeze a trial ephemeris and a prospective external test protocol."""
import hashlib,json,datetime,sys,csv
from pathlib import Path
p=Path('toi5709');lock=p/'freeze.json';T=286813592
if lock.exists() and '--verify' not in sys.argv:raise FileExistsError(lock)
files=['fit5709.py','lock5709.py','split.sha256.json','pilot_286813592.csv','toi5709/main.json','toi5709/posterior.csv','toi5709/events.csv','toi5709/test_plan.md']
data={}
for s in [22,45,46,49,72]:
 f=Path('observations')/str(T)/f'{s:03d}.json';m=json.loads(f.read_bytes())
 data[s]={k:m[k]for k in ['sector','sha256','url','quality_zero','extracted_sha']}
manifest=dict(files={f:hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in files},discovery=data)
if '--verify'in sys.argv:
 old=json.loads(lock.read_text())
 assert old['files']==manifest['files'] and old['discovery']=={str(k):v for k,v in data.items()}
else:
 manifest.update(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),tic=T,discovery_events=[22,46,49])
 lock.write_text(json.dumps(manifest,indent=2,sort_keys=True))
print(lock,hashlib.sha256(lock.read_bytes()).hexdigest())
