"""Deduplicate prior discovery clocks only after the new search is adjudicated."""
from pathlib import Path
import csv,json,io,gzip
import numpy as np,pandas as pd
from compacts_headers import keep,blob,sha
from block19_catalog import emit
import spectators_catalog as catalog
from search import phase
from spectators_history import R,F
OLD=R/'prior'
FIXED=[Path('findings')/n/'trials.csv'for n in ('everest','everest2')]
def stage():
    target=pd.read_csv(R/'sample.csv',usecols=['epic','train'])
    assert target.epic.is_unique and set(target.train)<=set((5,6))
    meta=[]
    for v in target.itertuples():
        for run in ('clean','results'):
            src=Path('tmp')/run/f'{v.epic}.json.gz'
            dst=OLD/run/src.name
            stamp=dict(epic=v.epic,campaign=v.train,role='prior_discovery_only',source=run,filename=str(dst),available=src.exists())
            if src.exists():
                packed=src.read_bytes()
                assert packed.startswith(b'\x1f\x8b') and len(packed)<200000
                keep(dst,packed);stamp['sha256']=sha(packed)
            meta.append(stamp)
    emit(R/'prior_receipts.csv',pd.DataFrame(meta))
    print('Discovery summaries copied without decoding',sum(row['available']for row in meta))
def previous():
    if catalog.ACTIVE is None:raise RuntimeError('No discovery release')
    q=catalog.assignments();stars=set(pd.read_csv(R/'sample.csv').epic)
    old=[]
    for z in pd.read_csv(R/'prior_receipts.csv').itertuples():
        assert z.epic in stars and z.campaign in (5,6)and z.role=='prior_discovery_only'
        assert (z.epic,z.campaign)in q
        if not z.available:continue
        p=Path(z.filename);assert p==OLD/z.source/f'{z.epic}.json.gz'
        b=p.read_bytes();assert sha(b)==z.sha256
        v=json.loads(gzip.decompress(b))
        if not v:continue
        assert v['epic']==z.epic
        for k in v['visits']:
            assert k['camp']==z.campaign and k['sha256']==q[z.epic,z.campaign]['SFF']
        for k in v['hits']:
            old.append(dict(epic=z.epic,sign=k['sign'],period=k['period'],first=k['first'],duration=k['duration'],source=z.source))
    for path in FIXED:
        with path.open('rb')as f:
            header=f.readline()
            # Filter by exact assigned EPIC before parsing any other column.
            data=header+b''.join(line for line in f if line.partition(b',')[0].strip().isdigit() and int(line.partition(b',')[0])in stars)
        x=pd.read_csv(io.BytesIO(data),usecols=['epic','sign','p','first','duration'])
        for r in x.itertuples():
            row=catalog.roster()[r.epic]
            assert row.train in ((5,),(6,))and q[(r.epic,row.train[0])]['source']==path.parent.name
            old.append(dict(epic=r.epic,sign=r.sign,period=r.p,first=r.first,duration=r.duration,source=path.parent.name))
    return pd.DataFrame(old)
def annotate():
    old=previous()
    ranks=pd.read_csv(F/'ranks.csv.gz')
    stamps=[]
    for row in ranks.itertuples():
        g=old[(old.epic==row.epic)&(old.sign==row.sign)]
        if not len(g):continue
        p=g.period.to_numpy();e=g['first'].to_numpy()
        d=(g.duration.to_numpy()+row.duration)*.5
        span=np.maximum(row.last-row.first,0.)
        good=(abs(p-row.period)*np.maximum(span/row.period,1.)<d)&(np.abs((row.first-e+.5*p)%p-.5*p)<d)
        for source in g.source.unique():
            u=good&(g.source==source)
            stamps.append(dict(epic=row.epic,sign=row.sign,rank=row.rank,source=source,n_prior=int((g.source==source).sum()),
               matched=int(u.sum()),period=row.period,epoch=row.epoch,classification='earlier_discovery_overlap'if u.any()else'no_direct_clock_match'))
    emit(F/'prior_clocks.csv.gz',old)
    emit(F/'prior_overlap.csv.gz',pd.DataFrame(stamps))
    print('Previous signed discovery clocks',len(old),'matching ranks',sum(x['matched']>0 for x in stamps))
if __name__=='__main__':stage()
