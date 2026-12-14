"""Replay censored discovery, signed controls and the two raw-baseline challenges."""
import argparse
from pathlib import Path
import json
import pandas as pd
import numpy as np
from block19_data import authorize,allocation,retrieve_masked,partition
from block19_catalog import DEST,OUT,emit,pin,sha
from block19_kernel import search
from block19_calibration import known,assess,measure,setup,inject
from block19_contrast import screen


def bind(digest,restore=False):
    authorize(digest,local=not restore)
    index=allocation()
    if restore:
        for e in index:retrieve_masked(e)
        print('Verified all 245 masked products and 12 known training products.')


def run(digest):
    bind(digest)
    clocks=known()
    results={v:[]for v in ('inventory','grid','fold','challenge','events','known','injection')}
    n=0
    for e,r in allocation().items():
        b=retrieve_masked(e)
        row,blocks=partition(b,r)
        row['ordinal']=n if r.role=='discovery'else -1
        results['inventory'].append(row)
        if r.role=='discovery':n+=1
        print('EPIC',e,r.role,'retained',row['retained'],'excluded',row['excluded'],flush=True)
        if not row['complete']:continue
        hits,stats=search(blocks,r,row)
        row['searched']=bool(stats)
        results['grid'].extend(dict(epic=e,role=r.role,**s)for s in stats)
        if r.role=='masked_control':
            results['known'].extend(assess(r,blocks,hits,clocks))
        else:
            for h in hits:
                summary,detail=screen(r,h,blocks)
                results['challenge'].extend(summary);results['events'].extend(detail)
                if h['shortlist']:
                    print('  shortlist',h['mode'],h['sign'],h['period'],h['raw_z'],h['raw_radius'],flush=True)
            if row['ordinal']%11==0:
                q=setup(r,row,row['ordinal'])
                for sign in (1,-1):
                    v,stats=search(inject(blocks,q,sign),r,row)
                    m=measure(v,q['p'],q['e'],q['d'],sign)
                    matched=measure(hits,q['p'],q['e'],q['d'],sign)
                    results['injection'].append(dict(**q,sign=sign,**m,prior_match=matched['recovered'],
                                                    trials=sum(x['phases']for x in stats)))
        results['fold'].extend(dict(epic=e,role=r.role,**h)for h in hits)
    assert n==245
    files={}
    for label,rows in results.items():
        frame=pd.DataFrame(rows)
        table=OUT/(label+('.csv.gz'if label in ('grid','fold','challenge','events')else '.csv'))
        emit(table,frame)
        files[str(table)]=sha(table.read_bytes())
        print(label,len(frame))
        if label=='fold':
            keep=frame.loc[(frame.role=='discovery')&frame.shortlist.fillna(False)].sort_values('rating',ascending=False)
            table=OUT/'shortlist.csv'
            emit(table,keep);files[str(table)]=sha(table.read_bytes())
            print('Shortlist',keep.groupby(['mode','sign']).size().to_dict())
    doc=dict(lock=digest,products=files)
    pin(OUT/'results.json',(json.dumps(doc,indent=2)+'\n').encode())


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('seal')
    modes=ap.add_mutually_exclusive_group(required=True)
    modes.add_argument('--restore',action='store_true',help='Rebuild only masked training caches and named controls')
    modes.add_argument('--offline',action='store_true',help='Run scientific analysis on verified receipts only')
    modes.add_argument('--metadata',action='store_true',help='Check signed inventory without touching observations')
    a=ap.parse_args()
    if a.offline:run(a.seal)
    else:bind(a.seal,a.restore)
