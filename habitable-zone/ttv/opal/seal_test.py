"""This creates a proposal only. The independently verified remote controls the test release."""
from test_lock import *
def create(root=D):
 assert __debug__ and not any((root/n).exists()for n in ['forecast','unlock.json','tests'])
 rec,train,test=audit(root);signs(root);data=family(root)
 files=SEAL+"""allocation.json allocation.sha256 release.json receipts.jsonl.gz calibration.json evidence.csv.gz
 alternative.py cross_star.json local.json prior.py inspect_prior.py community.json metadata_fetch.py prior_live.py
 crosscheck.py clock.py promote.py shortlist.csv opportunity.csv opportunity.py test_score.py verify_score.py
 family.py calibration_test.json calibrate_score.py test_lock.py reserve.py seal_test.py PROTOCOL.md""".split()
 for pattern in ['cal_scan/*.json','derived/*.json','derived/*.npz','scan/*.json','injected/*.json','clock/*/prediction.json','stress/*.json','stress/*.csv.gz','prior/*/*.meta.json','prior/*/screen.json','prior/*/first_screen.json','prior/*/errors.log','prior/*/*.csv','prior/*/zenodo.json','prior/*/datacite.json']:
  files.extend(sorted(str(p.relative_to(root))for p in root.glob(pattern)))
 q=root/'forecast';q.mkdir()
 save(q/'family.json',data);files.append('forecast/family.json')
 assert len(files)==len(set(files))
 for n in files:assert (b'/'+b'Users/')not in (root/n).read_bytes(),n
 lock=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),allocation=LOCK,discovery_commit=REMOTE,scope='Kepler three fixed LIGHTCURVE prefixes after remote verification and explicit release. No TESS or other data.',files=[v['key']for g in data.values()for v in g[0]['test']],inputs={n:digest(root/n)for n in sorted(files)})
 save(q/'lock.json',lock)
 with (q/'lock.sha256').open('x')as f:print(digest(q/'lock.json')+'  lock.json',file=f)
 print(verify_test(root)[0],len(files),sum((root/p).stat().st_size for p in files))
if __name__=='__main__':create()
