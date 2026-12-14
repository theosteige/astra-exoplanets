"""Review preliminary repository hits and check concurrently allocated UVES directions."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from block19_catalog import DEST,pin,sha,read
from block19_identifiers import ASSIGNMENT
from reseed_catalog import AGES
from nearby_catalog import guard

SKIP=(212359362,)


def review(uves):
    data=(DEST/'sample.csv').read_bytes()
    assert sha(data)==ASSIGNMENT
    v=json.loads((DEST/'identifiers.json').read_bytes())
    assert v['assignment']==ASSIGNMENT
    hits=[(q['epic'],q['field'])for k in v['sources'].values()for q in k['hits']]
    assert sorted(hits)==[('206121763','tid'),('206423505','Gaia'),('212359362','Gaia'),('247458708','prior_control')]
    x=read(DEST/'sample.csv')
    u=pd.read_csv(uves,dtype={'source_id':str,'tic':str})
    assert len(u)==36
    d=[]
    for age in AGES:
        u['ra']=u.ra16+(age-16.)*u.pmra.fillna(0.)/(3.6e6*np.cos(np.deg2rad(u.dec16)))
        u['dec']=u.dec16+(age-16.)*u.pmdec.fillna(0.)/3.6e6
        sep,dup,bad=guard(x,u.copy(),(None,'tic','source_id','ra','dec'),400.,AGES)
        assert not bad.any()
        d.append(sep.min())
    print('UVES',min(d),flush=True)
    meta=dict(sample=ASSIGNMENT,guarded=246,eligible=245,no_access=list(SKIP),
              prior='Exact identifiers in the three complete repository snapshots and a positive control. See identifiers.json.',
              review={'206121763':'A TIC-matching decimal fraction in a different EPIC file. Adjacent byte is a period.',
                      '206423505':'Gaia identifier used as a scrambled proper motion in a control_passes table, block ct. No orbit claimed by that row.',
                      '212359362':'Gaia identifier in triples_399.json. Remove as a previously analyzed hierarchical system. No need for orbital parameters.',
                      '247458708':'Positive identifier control only. No data access.'},
              late_UVES_guard=dict(sha256=sha(uves.read_bytes()),sources=len(u),threshold_arcsec=400.,
                                   min_arcsec=float(min(d)),epoch_offsets_yr_from_2000=AGES,identity_overlap=False))
    pin(DEST/'exclusions.json',(json.dumps(meta,indent=2)+'\n').encode())


if __name__=='__main__':
    import sys
    review(Path(sys.argv[1]))
