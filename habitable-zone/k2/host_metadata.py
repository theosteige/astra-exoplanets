"""Static TIC stellar metadata, public K2 product names and holdout geometry.

No time series are fetched, including from the MAST script products. The scripts
are opaque text and are never executed. The entire stellar inventory is scanned
before selecting any host.
"""
from pathlib import Path
import gzip,io,json,sys,re,time
import pandas as pd
import numpy as np
from burst import send,URL,COLUMNS
from acquire import A,D,sha,session,stamp
from host_inventory import DEST,pin,store
from catalog_superstamps import ROOT


def manifest():
    links={'c19':'https://archive.stsci.edu/missions/k2/download_scripts/lightcurves/all/c19_lc_all_wget.txt'}
    links.update({f'sff{c}':ROOT+f'k2sff/download_scripts/hlsp_k2sff_k2_lightcurve_c{c:02}_kepler_v1_bulk-dl-llc.sh'
                  for c in (3,12)})
    seen={}
    for key,url in links.items():
        p=DEST/(key+'_ids.txt.gz')
        meta=p.with_suffix('.json')
        if p.is_file()and meta.is_file():
            record=json.loads(meta.read_bytes())
            assert record['url']==url and record['ids_sha256']==sha(p.read_bytes())
            ids=gzip.decompress(p.read_bytes()).decode().splitlines()
        else:
            with session().get(url,timeout=(12,55))as r:
                r.raise_for_status();b=r.content
            if key=='c19':ids=sorted(set(re.findall(rb'ktwo(\d{9})-c19_llc\.fits',b)))
            else:ids=sorted(set(re.findall(rb'lightcurve_(\d{9})-c%02d_kepler'%int(key[3:]),b)))
            print(key,len(ids),b[:95],flush=True)
            if key=='c19':assert len(ids)>9000
            else:assert len(ids)>11000
            pin(p,gzip.compress(b'\n'.join(ids)+b'\n',mtime=0))
            record=dict(url=url,sha256=sha(b),size=len(b),n=len(ids),ids_sha256=sha(p.read_bytes()),utc=stamp())
            pin(meta,(json.dumps(record,indent=2)+'\n').encode())
            ids=[a.decode()for a in ids]
        seen[key]=set(ids)
    return seen


def targets():
    seen=manifest()
    fields=pd.read_csv(DEST/'census.csv.gz',dtype={'epic':str,'tid':str,'Gaia':str})
    hosts=fields[fields.possible].copy()
    pair=pd.read_csv(A/'k2ticxmatch_20210831.csv.gz',dtype=str,keep_default_na=False)
    pair['duplicate_tic']=pair.tid.duplicated(False)
    pair=pair[pair.campaign.isin(['12,19','3,19','E,12,19'])].copy()
    pair['c19']=pair.epic.isin(seen['c19'])
    pair['train']=np.where(pair.campaign.eq('3,19'),3,12)
    pair['has_sff']=[e in seen['sff'+str(c)]for e,c in zip(pair.epic,pair.train)]
    pair['overlaps_host']=pair.epic.isin(fields.epic)
    pair['usable_metadata']=pair.c19&pair.has_sff&~pair.duplicate_tic&pair.tid.str.isdigit()
    print('C19 metadata',len(pair),pair.c19.sum(),pair.has_sff.sum(),pair.usable_metadata.sum(),flush=True)
    store('c19_index',pair)
    ok=pair[pair.usable_metadata]
    return sorted(set(hosts.tid.astype(int))|set(ok.tid.astype(int)))


def collect():
    ids=targets();receipts=[];records=[]
    for i in range(0,len(ids),830):
        group=ids[i:i+830]
        h=sha(','.join(map(str,group)).encode())
        p=DEST/f'tic_{i:05}.json.gz';meta=p.with_suffix('.receipt')
        if p.is_file()and meta.is_file():
            q=json.loads(meta.read_bytes());body=gzip.decompress(p.read_bytes())
            assert q['ids']==h and q['sha256']==sha(body)
        else:
            body=send(group)
            pin(p,gzip.compress(body,mtime=0))
            q=dict(url=URL[:-1],columns=COLUMNS,service='Mast.Catalogs.Filtered.Tic.Rows',
                   n=len(group),ids=h,sha256=sha(body),bytes=len(body),utc=stamp())
            pin(meta,(json.dumps(q,indent=2)+'\n').encode())
            time.sleep(.5)
        b=json.loads(body);assert b['status']=='COMPLETE'
        assert all(int(z['ID'])in group for z in b['data'])
        receipts.append(q);records.extend(b['data'])
        print(i,len(group),len(b['data']),flush=True)
    print('Recovered',len(records),'of',len(ids),flush=True)


if __name__=='__main__':
    if '--manifest'in sys.argv:manifest()
    else:collect()
