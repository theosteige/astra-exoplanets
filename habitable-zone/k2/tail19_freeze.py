"""Freeze both signs, roster, original catalog metadata and release constraints."""
from pathlib import Path
import json,sys
import pandas as pd
from acquire import D,sha,stamp
from precision_freeze import dependencies
from singlefold_kernel import mock
from sparse_event_search import mock as sparse_mock
from tail19_data import DEST,assigned,authorize,allowed,pin
from host_inventory import DEST as CAT
from tail19_fields import ASSIGNMENT


def main():
    assert sha((DEST/'sample.csv').read_bytes())==ASSIGNMENT
    m=pd.read_csv(DEST/'sample.csv')
    x=pd.read_csv(DEST/'fields.csv',dtype={'ref_source_id':str})[['epic','ref_matched','ref_source_id']]
    x=m[['epic','tid','scope','train','test','external_use']].merge(x,validate='one_to_one')
    x['release']=x.ref_matched
    x['access']=x.release.map({True:'discovery_only',False:'withhold_ambiguous_identity'})
    pin(DEST/'allocation.csv',x.to_csv(index=False,lineterminator='\n').encode())
    path=DEST/'mock.json'
    pin(path,(json.dumps({'fold':mock(),'sparse':sparse_mock()},indent=2)+'\n').encode())
    items=dependencies([Path(a+'.py')for a in ('tail19_data','tail19_plan','tail19_fields','tail19_collateral',
        'tail19_search','tail19_freeze','host_inventory','host_metadata','host_extra','host_refine','host_blends','host_ucd')])
    items.update([Path(a)for a in ['coherent.cpp','singlefold.cpp','design/history.csv','design/sample.csv',
        'design/split.json','design/inputs.csv','design/everest/receipts.csv','design/everest/split.json',
        'design/everest/sample.csv','design/singlefold/PROTOCOL.md','design/sparse_events/PROTOCOL.md','design/optics/source.json']])
    items.update(DEST/a for a in ('sample.csv','fields.csv','peers.csv','allocation.csv','coralie.csv',
        'crosschecks.csv','crosschecks.json','products.csv','mock.json','PROTOCOL.md'))
    items.update(p for p in CAT.iterdir()if p.is_file())
    items.update((CAT/'fields').glob('g4_*.csv.json'));items.update((CAT/'fields').glob('ucd_*.csv.json'))
    items.add(CAT/'fields/espucd.csv')
    items.update((DEST/'gaia').glob('g4_*.csv.json'))
    f=DEST/'split.json'
    started=json.loads(f.read_bytes())['utc']if f.exists()else stamp()
    info=dict(utc=started,allocation=sha((DEST/'allocation.csv').read_bytes()),selection=ASSIGNMENT,
        allowed={'C12':143,'C2':1,'C15':1,'published_controls':4},blocked_ambiguous=7,
        constraint='First discovery pair in allocation only where release is True, plus four signed controls. No C19 or external observations.',
        files={str(p):sha(p.read_bytes())for p in sorted(items)})
    pin(f,(json.dumps(info,indent=2)+'\n').encode())
    digest=sha(f.read_bytes());authorize(digest)
    a=assigned()
    assert len(a)==149 and set(x[x.release].epic)=={e for e,(r,v)in a.items()if r.role=='discovery'}
    for row in x.itertuples():
        for c in [19,3,5,16,17,18]+([row.train]if not row.release else []):
            try:allowed(row.epic,c)
            except ValueError:continue
            raise ValueError('Invalid release pair')
    for e,(r,v)in a.items():assert allowed(e,r.train[0])[0]is r
    print('Sealed',len(items),'files,',len(a),'pairs, SHA-256',digest)


if __name__=='__main__':main()
