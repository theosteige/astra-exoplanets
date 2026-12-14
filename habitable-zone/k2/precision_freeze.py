"""Confirm discovery roles and seal the source, metadata, clock and guard snapshots."""
from pathlib import Path
import ast
import json
import sys
from acquire import D, sha, stamp
from acquire_ext import LOCKS
from precision_plan import main as plan, TRIALS
from precision_catalog import OUT, SRC, table
from nearby_catalog import pin


def dependencies(start):
    todo=list(start)
    found=set()
    while todo:
        p=todo.pop()
        if p in found:
            continue
        found.add(p)
        # select_sample is imported for the geometry helpers only. Rebuilding
        # the older unfiltered catalog snapshot is outside this frozen search.
        if p.name=='select_sample.py':
            continue
        tree=ast.parse(p.read_text())
        for node in ast.walk(tree):
            names=([s.name for s in node.names]if isinstance(node,ast.Import) else
                   [node.module]if isinstance(node,ast.ImportFrom) else [])
            for name in names:
                if not name:
                    continue
                path=Path(name.split('.')[0]+'.py')
                if path.is_file():
                    todo.append(path)
    return found


def main():
    plan()
    sample=table(OUT/'sample.csv')
    controls=table(OUT/'controls.csv')
    assert len(sample)==219 and len(controls)==12
    assert sample.epic.is_unique and sample.tid.is_unique and not set(sample.epic)&set(controls.epic)
    assert not set(sample.epic)&{'247458708','234047086'}
    assert set(sample.train)<={1,2,3,4,5,6,7,8,102,112,12,13,14,15,16,17,18}
    assert sum(sample.TESS>=2)==118 and sum(sample.n_geom>=2)==181
    items=dependencies([Path('precision_'+name+'.py') for name in ('catalog','plan','fetch','search','freeze')])
    items.update([OUT/name for name in ['sample.csv','controls.csv','guards.csv','sources.json','audit.csv',
                                       'positions.csv','tic.csv','imaging.csv','PROTOCOL.md']])
    items.update([Path('sequence_k2.cpp'),TRIALS,D/'split.json',D/'inputs.csv',D/'history.csv',
                  D/'everest/receipts.csv',D/'everest/sample.csv',D/'everest/split.json',D/'tic_extension.json',
                  SRC/'history.csv',SRC/'inputs.csv',SRC/'sample.csv',SRC/'split.json'])
    f=OUT/'split.json'
    when=json.loads(f.read_bytes())['utc'] if f.is_file() else stamp()
    info=dict(utc=when,parent=LOCKS['external'],science=len(sample),controls=len(controls),
              access='First assigned K2 discovery visits only. All test and external measurements remain reserved.',
              files={str(path):sha(path.read_bytes())for path in sorted(items)})
    pin(f,(json.dumps(info,indent=2)+'\n').encode())
    from precision_fetch import authorize,roster,known_hashes,allowed
    seal=sha(f.read_bytes())
    authorize(seal)
    hashes=known_hashes()
    for e,r in roster().items():
        c=r.train[0]
        assert allowed(e,c)==r
        assert (e,c) in hashes['control_sff' if r.control else 'science_sff']
        if r.control:
            assert (e,c) in hashes['control_fcor']
        for other in {101,111,c+1}:
            try:
                allowed(e,other)
            except ValueError:
                continue
            raise RuntimeError('Invalid campaign accepted')
    print('Sealed',len(items),'files,',len(roster()),'discovery-only pairs, SHA-256',seal)


if __name__=='__main__':
    main()
