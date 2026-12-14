"""Verify the discovery-side supplement and the preserved missed prediction."""
from c12_archive import BASE,RESULT,sha,pin,serialize
from pathlib import Path
import json

if __name__=='__main__':
    files=[Path(p)for p in ('c12_hole_audit.py','c12_check_peaks.py','c12_geometry.py','c12_supplement.py')]
    path=RESULT/'products.json'
    assert sha(path.read_bytes())=='dd91b5fddb8dacdb9b9f3b36d25a7fb786b7cab75e02e45a6d4b2a8d4f15b9ad'
    for p,h in json.loads(path.read_bytes()).items():assert sha(Path(p).read_bytes())==h
    q=json.loads((RESULT/'verdict.json').read_bytes())
    assert q['supported']and not q['recovered']and q['evaluated']
    files.extend([path,BASE/'RESULT.md'])
    files.extend([BASE/'arm_diagnostics'/p for p in (
        'README.md','anchors.csv','phase.csv.gz','peaks.csv','summary.csv','depths.csv','local.csv','geometry.json')])
    out=BASE/'supplement.json'
    pin(out,serialize({str(p):sha(p.read_bytes())for p in sorted(files)}))
    print(out,sha(out.read_bytes()))
