"""Strict discovery-only reader for censored K2SFF and 12 spent controls."""
from __future__ import annotations
from pathlib import Path
from types import SimpleNamespace
from functools import lru_cache
import csv,json,sys
import numpy as np
from acquire import paths,sample,retrieve
from acquire_ext import ext_sample,obtain
from block19_plan import A,BASE,DEST,PRE,D,CONTROL,read,sha
from block19_identifiers import ASSIGNMENT
from search import CAD,series
from block19_exclusions import SKIP
from coherent_data import offline

EDGE=.25
ACTIVE=None


def authorize(seal,local=True):
    global ACTIVE
    if not __debug__:raise RuntimeError('Do not optimize out integrity guards')
    if local:sys.addaudithook(offline)
    b=(DEST/'lock.json').read_bytes()
    if sha(b)!=seal:raise ValueError('External design digest required')
    spec=json.loads(b)
    assert spec['assignment']==ASSIGNMENT and spec['parent']==PRE and spec['edge_days']==EDGE
    for name,digest in spec['inputs'].items():
        if sha(Path(name).read_bytes())!=digest:raise ValueError('Changed input '+name)
    ACTIVE=(seal,local)
    return spec


@lru_cache()
def allocation():
    assert ACTIVE
    assert sha((DEST/'sample.csv').read_bytes())==ASSIGNMENT
    rows=list(csv.DictReader((DEST/'receipts.csv').open()))
    science=read(DEST/'sample.csv')
    controls=read(D/'precision/controls.csv')
    assert len(science)==246 and tuple(controls.epic.astype(int))==CONTROL
    assert len(rows)==258
    sources={}
    for v,m in zip(list(science.to_dict('records'))+list(controls.to_dict('records')),rows,strict=True):
        e,c=int(v['epic']),int(v['train'])
        assert int(m['epic'])==e and int(m['campaign'])==c and e not in sources
        if m['role']=='discovery':
            assert e not in CONTROL and v['test']=='blocked' and v['block']=='reserved'
            assert v['external_use']=='forbidden' and v['role']=='censored_discovery'
            original=ext_sample('blocked')[e]
            assert original.kind=='blocked' and original.train==(c,) and int(v['tid'])==original.tid
            assert int(m['excluded'])>=500 and m['raw']!=m['sha256']
        else:
            assert m['role']=='masked_control' and e in CONTROL
            prev=sample()[e]
            assert prev.control and c in prev.train and c not in prev.test
        if e in SKIP:continue
        v.update(epic=e,train=c,role=m['role'],receipt=m)
        sources[e]=SimpleNamespace(**v)
    assert len(sources)==257 and not set(SKIP).intersection(sources)
    return sources


def retrieve_masked(e):
    assert ACTIVE
    r=allocation()[e]
    c,m=r.train,r.receipt
    if r.role=='discovery':
        p=A/'blocked'/f'{e}_c{c}.txt.gz'
        if ACTIVE[1]:assert p.is_file() and p.with_suffix('.json').is_file()
        b,q=obtain('blocked',e)
        assert q['lock']==PRE and q['epic']==e and q['code']==c
        assert q['raw_sha256']==m['raw'] and q['n_excluded']==int(m['excluded'])
        assert q['n_train']==int(m['retained']) and q['first']==float(m['first'])
    else:
        assert e in CONTROL and r.role=='masked_control'
        if ACTIVE[1]:assert all(p.is_file()for p in paths(e,c))
        b,q=retrieve(e,c)
        assert q['mode']=='train' and q['epic']==e and q['camp']==c
    assert sha(b)==m['sha256']
    return b


def partition(b,r):
    """Verify timestamps and isolate arms before any numeric flux parsing."""
    header,*lines=b.splitlines()
    lines=[v for v in lines if v.strip()]
    times=np.array([float(v[:v.index(b',')]) for v in lines])
    assert np.isfinite(times).all() and (np.diff(times)>0).all()
    first=times[0]
    left,right=first+28.,first+47.
    inside=(times>=left)&(times<right)
    if r.role=='discovery':
        assert first==float(r.receipt['first']) and not inside.any()
        assert len(lines)==int(r.receipt['retained'])
        withheld=int(r.receipt['excluded'])
    else:
        assert r.role=='masked_control' and r.epic in CONTROL
        withheld=inside.sum()
    row=dict(epic=r.epic,campaign=r.train,role=r.role,first=first,left=left,right=right,
             excluded=withheld,retained=int((~inside).sum()),sha256=r.receipt['sha256'])
    blocks=[]
    for key,before in [('L',True),('R',False)]:
        anchor=left if before else right
        outer=times<left if before else times>=right
        offset=(left-times)if before else(times-right)
        mask=offset>=EDGE+.5*CAD
        assert not (inside&mask).any()
        take=np.flatnonzero(mask)
        row[key+'_rows']=len(take)
        row[key+'_trim']=int(outer.sum()-len(take))
        row[key+'_archived_edge']=times[outer][-1 if before else 0]if outer.any()else np.nan
        row[key+'_used_edge']=times[mask][-1 if before else 0]if mask.any()else np.nan
        row[key+'_shutter_d']=float(np.min(offset[mask])-.5*CAD)if mask.any()else np.nan
        if len(take)<100:
            blocks.append(None);continue
        arm=b'\n'.join([header]+[lines[k]for k in take])+b'\n'
        row[key+'_sha']=sha(arm)
        block=series(arm)
        if block is not None:
            t,y=block
            assert np.min(abs(t-anchor))>=EDGE+.5*CAD
            row[key+'_valid']=len(t)
        blocks.append(block)
    row['nearest_gap_d']=row['R_archived_edge']-row['L_archived_edge']
    row['analysis_gap_d']=row['R_used_edge']-row['L_used_edge']-CAD
    if np.isfinite(row['analysis_gap_d']):assert row['analysis_gap_d']>=19.+2*EDGE
    row['complete']=all(b is not None for b in blocks)
    return row,blocks
