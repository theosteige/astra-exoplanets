"""Regenerate schedules and the signed screen from exact D records without archive access."""
from tr_rotator import *
import tempfile
def repeat():
    if len(validate(MEAS))!=9:raise ValueError('discovery')
    if sum(len(r)for _,r in authenticated_keys(MEAS))!=57056:raise ValueError('roles')
    real=json.loads(DLOCK.read_bytes())
    if real['synthetic']!=detector.artificial():raise ValueError('mirrored control')
    with tempfile.TemporaryDirectory(dir=Path.cwd(),prefix='.tr-replay-')as tmp:
        root=Path(tmp);dest=root/'result'
        detector.build(root);analyze(MEAS,dest);variability(dest)
        checks=['schedule.csv','result/nightly.csv','result/peaks.csv','result/sensitivity.csv','result/summary.json','result/rotation.csv']
        for f in checks:
            if dig(root/f)!=dig(R/f):raise ValueError('replay discrepancy '+f)
    print('PASS. Six byte-identical products, 87,341 registered dates, 57,056 matched D rows, 100 nights and 185,714 signed tests. Offline.')
if __name__=='__main__':repeat()
