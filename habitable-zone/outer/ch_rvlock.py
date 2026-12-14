"""Issue the candidate-clock and RV access freeze. No per-epoch velocities are read."""
import json,hashlib,math
from pathlib import Path
import numpy as np
from ch_fetch import LOCK,roster,C,read,digest,now
from ch_modes import M,TARGETS,selected
from ch_rvguard import R
from ch_rvcore import selfcheck
from ch_rvread import ESP_URL,UV_URLS
def main():
    target=R/'freeze.json'
    if target.is_file():raise FileExistsError(target)
    roster();selfcheck()
    clocks=[]
    for t in TARGETS:
        fit=json.loads((M/f'{t}_main.json').read_bytes());g=selected(t)
        events=[dict(sector=x['sec'],cycle=x['n'],bjd_tdb=x['btjd']+2457000.,discovery_score=x['z1']) for x in json.loads(g['details'])]
        clocks.append(dict(tic=t,host=g['host'],summary=fit,events=events,source='TESS discovery only',transit_sign=1,rv_sign='-sin',negative_control='+sin',posterior_draws=4096,epochs=f'cheops/modes/{t}_epochs.csv'))
    inputs=[Path(k) for k in 'acquire.py search.py native.py deep_scan.py deep_inventory.py deep_rank.py deep_kernel.py triage.py transit_kernel.cpp late_kernel.py tglc.py fallback.py timetable.csv prior_art.py kb_fetch.py kb_series.py kb_scan.py kb_guided.cpp kb_guided.py kb_stress.py'.split()]
    inputs.extend(sorted(Path('.').glob('ch_*.py')))
    inputs.extend(C/name for name in 'allocation.json products.json.gz scans.json.gz guided.json.gz dense.json.gz summary.json agreement.csv pairs.csv stress.csv stress_events.csv gj251.csv ttv.csv wings.csv inner_control.csv supplement.csv catalog_check.json published.csv identifier_hits.csv aliases.csv controls.csv exofop.csv'.split())
    inputs.extend(sorted(M.glob('*.csv')));inputs.extend(sorted(M.glob('*.json')))
    inputs.extend(sorted(R.glob('*.json')));inputs.extend([R/'exposures.csv',R/'protocol.md'])
    if len(inputs)!=len(set(inputs)):raise ValueError('duplicate input')
    doc=dict(utc=now(),allocation=LOCK,stage='RV pilot. No held-out transit files authorized.',clocks=clocks,primary=ESP_URL,optional=UV_URLS,
        files={str(p):digest(p)for p in inputs})
    target.write_text(json.dumps(doc,sort_keys=True,indent=2)+'\n')
    print(len(inputs),digest(target),sum(p.stat().st_size for p in inputs))
if __name__=='__main__':main()
