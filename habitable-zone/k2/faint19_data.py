"""Explicitly limited access to pre-existing K2SFF copies and assigned controls."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
import csv,json,sys
import numpy as np
from acquire import A,D,sha,paths,sample,retrieve
from acquire_ext import LOCKS,ext_sample,obtain
from coherent_data import offline
from block19_catalog import DEST,OUT,PRE,read,emit,pin
from block19_data import EDGE,partition
from extended19_controls import NEW as prior,EXTRA,CONTROL
from extended19_data import additional_mask,dictionary
from faint19_guard import OUT as NEW,UNUSED
from faint19_identifiers import ASSIGNMENT

RESULTS=Path('findings/faint19')
ACTIVE=None


def authorize(digest,restore=False):
    global ACTIVE
    if not __debug__:raise RuntimeError('Integrity checks require unoptimized Python')
    if not restore:sys.addaudithook(offline)
    raw=(NEW/'plan.json').read_bytes()
    if sha(raw)!=digest:raise ValueError('Independent registration digest required')
    q=json.loads(raw)
    assert q['sample']==ASSIGNMENT and q['parent']==PRE
    for file,h in q['inputs'].items():
        if sha(Path(file).read_bytes())!=h:raise ValueError('Changed input '+file)
    ACTIVE=(digest,restore)


@lru_cache()
def catalog():
    assert ACTIVE
    assert sha((NEW/'sample.csv').read_bytes())==ASSIGNMENT
    source=dictionary(NEW/'receipts.csv')
    additional=dictionary(prior/'additional_receipts.csv')
    assert len(source)==453 and set(additional)==set(EXTRA)
    archive=ext_sample('blocked')
    rows={}
    for i,v in enumerate(read(NEW/'sample.csv').to_dict('records')):
        e=int(v['epic']);c=int(v['train']);a=archive[e];m=source[e]
        assert v['test']=='blocked' and v['role']=='censored_discovery' and v['block']=='reserved'
        assert v['external_use']=='forbidden' and a.kind=='blocked' and a.train==(c,) and a.tid==int(v['tid'])
        assert e not in EXTRA and e not in CONTROL and m['role']=='discovery'
        assert int(m['campaign'])==c and int(m['excluded'])>=500 and m['raw']!=m['sha256']
        v.update(epic=e,train=c,role='discovery',stage='blocked',ordinal=i,receipt=m)
        rows[e]=SimpleNamespace(**v)
    previous=set(read(DEST/'sample.csv').epic.astype(int))|set(read(prior/'sample.csv').epic.astype(int))|set(read(UNUSED/'sample.csv').epic.astype(int))
    assert len(rows)==441 and not previous.intersection(rows)
    for v in read(D/'precision/controls.csv').to_dict('records'):
        e=int(v['epic']);c=int(v['train']);m=source[e];a=sample()[e]
        assert e in CONTROL and m['role']=='masked_control'and int(m['campaign'])==c
        assert a.control and c in a.train and c not in a.test
        v.update(epic=e,train=c,role='masked_control',stage='train',ordinal=-1,receipt=m)
        rows[e]=SimpleNamespace(**v)
    for v in read(prior/'controls.csv').to_dict('records'):
        e=int(v['epic']);c=int(v['train']);m=additional[e];stage=EXTRA[e]
        a=ext_sample(stage)[e]
        assert v['stage']==m['stage']==stage and a.kind==stage and a.train==(c,)
        assert a.known=='True' and int(m['campaign'])==c and a.tid==int(v['tid'])
        v.update(epic=e,train=c,role='masked_control',ordinal=-2,receipt=m)
        rows[e]=SimpleNamespace(**v)
    assert len(rows)==460 and not previous.intersection(rows)
    return rows


def groups():
    queue=defaultdict(dict)
    for e,r in catalog().items():queue[r.train][e]=r
    return queue


def get(e):
    assert ACTIVE
    r=catalog()[e];m=r.receipt;c=r.train
    if r.stage=='train':
        assert e in CONTROL and r.role=='masked_control'
        if not ACTIVE[1]:assert all(p.is_file()for p in paths(e,c))
        b,q=retrieve(e,c)
        assert q['epic']==e and q['camp']==c and q['mode']=='train'
    else:
        assert r.stage=='blocked' or (e in EXTRA and EXTRA[e]=='external'and r.role=='masked_control')
        p=A/r.stage/f'{e}_c{c}.txt.gz'
        if not ACTIVE[1]:assert p.is_file() and p.with_suffix('.json').is_file()
        b,q=obtain(r.stage,e)
        assert q['lock']==LOCKS[r.stage] and q['epic']==e and q['code']==c
        assert q['raw_sha256']==m['raw'] and q['first']==float(m['first'])
        assert q['n_train']==int(m['retained']) and q['n_excluded']==int(m['excluded'])
    assert sha(b)==m['sha256']
    return b


def masked(e):
    r=catalog()[e]
    b=get(e)
    inv,arms=additional_mask(b,r)if e in EXTRA else partition(b,r)
    if inv['complete']:
        assert inv['analysis_gap_d']>=19.+2*EDGE
        assert all(inv[s+'_shutter_d']>=EDGE for s in ('L','R'))
        assert arms[0][0][-1]<inv['left']-.25 and arms[1][0][0]>inv['right']+.25
    return inv,arms
