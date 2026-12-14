"""Summarize both signs, negative controls and rank efficiency after discovery."""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from acquire import sha
from nearby_catalog import pin
from singlefold_data import authorize,roster
from singlefold_search import OUT


def get(name):
    try:return pd.read_csv(OUT/(name+'.csv'+('.gz'if name in ('trials','tests','grid','events')else'')))
    except pd.errors.EmptyDataError:return pd.DataFrame()


def main(digest):
    authorize(digest)
    inv=get('inventory');design=roster()
    assert len(inv)==len(design)==643 and set(inv.epic)==set(design)
    assert all((r.campaign,)==design[r.epic].train for r in inv.itertuples())
    grid=get('grid');mocks=get('mocks');controls=get('controls')
    inj=get('injections');seeds=get('trials');tests=get('tests');leaders=get('leaders')
    assert len(mocks)==8 and len(controls)==4 and len(inj)==122
    assert set(inj.epic)=={e for e in design if design[e].role=='discovery' and e%13==0}
    assert all(set(a.sign)=={1,-1} for _,a in inj.groupby('epic'))
    pset=set(controls.epic)
    assert not pset&set(tests.epic)and set(tests.epic)<=set(design)
    if len(leaders):
        assert leaders.accepted.all() and not leaders.duplicated(['epic','sign']).any()
    text=['# Signed one-campaign K2 results','',
          'This reuses selected discovery data. The two reductions share exposures. No C16, C17, C18 or other new observation enters the search.',
          '',f'The input digest is `{digest}`. All 643 assigned discovery pairs were checked against their campaign and product receipts. The search covers 640 stars and three control systems. It evaluated {int(grid.phases.sum()):,} coarse period and phase combinations, including {int(grid.supported.sum()):,} with at least three supported event centers. Adjacent trials, templates and the two signs are correlated.',
          '','## Published controls','',
          '| Planet | Dim rank | Bright rank | FCOR | K2SFF | FCOR with reset offsets |',
          '|---|---:|---:|---:|---:|---:|']
    def rank(z):return str(int(z))if np.isfinite(z)else '—'
    for v in controls.itertuples():
        text.append(f'| {v.name} | {rank(v.dip_rank)} | {rank(v.rise_rank)} | {v.FCOR_z:.2f} | {v.SFF_z:.2f} | {v.reset_z:.2f} |')
    text+=['','The rank is the first blind match among the top 16 for that sign. The three final columns are fixed-catalog ephemeris scores. Blank ranks indicate no qualifying match.','',
           '## Injection comparison','',
           'Both methods used the same paired injections into 61 discovery light curves. Ranks are evaluated before the local quality and HZ cuts. These counts do not measure end-to-end completeness. The two algorithms differ in detrending profiles, duration and period grids, seeding and ranking, even with identical input series and aligned period bounds.',
           '','| Sign | Nominal S/N | Trials | Dense fold top 16 | Peak pair top 16 | Dense fold top 5 | Peak pair top 5 | Wrong sign dense / pair |',
           '|---|---:|---:|---:|---:|---:|---:|---:|']
    for s,kind in [(1,'Dip'),(-1,'Brightening')]:
        a=inj[inj.sign==s]
        for val,b in [*a.groupby('desired'),('All',a)]:
            text.append(f'| {kind} | {val} | {len(b)} | {b.fold_rank.count()} | {b.seed_rank.count()} | {(b.fold_rank<=5).sum()} | {(b.seed_rank<=5).sum()} | {(b.fold_wrong>0).sum()} / {(b.seed_wrong>0).sum()} |')
    text+=['','## Exploratory selection','',
           '| Sign | Seeds | Local fits attempted | Accepted clocks | Stars | Highest rank score | At least 5 | At least 6 |',
           '|---|---:|---:|---:|---:|---:|---:|---:|']
    for s,kind in [(1,'Dip'),(-1,'Brightening')]:
        a=tests[tests.sign==s];b=leaders[leaders.sign==s]if len(leaders)else pd.DataFrame({'rank_score':[]})
        xs=seeds[(seeds.sign==s)&~seeds.epic.isin(pset)]
        top=f'{b.rank_score.max():.2f}' if len(b)else '—'
        text.append(f'| {kind} | {len(xs)} | {len(a)} | {a.accepted.sum()} | {len(b)} | {top} | {(b.rank_score>=5).sum()} | {(b.rank_score>=6).sum()} |')
    text+=['','The ranking uses the best passing clock per star per sign. Brightenings indicate the size of a search-selected noise tail, but stellar flares and pipeline artifacts can be asymmetric. A high score does not establish a new planet or a false-positive probability. All later visits remain reserved until an independent forecast is approved.']
    pin(OUT/'SEARCH.md',('\n'.join(text)+'\n').encode())
    names=['mocks.csv','inventory.csv','trials.csv.gz','tests.csv.gz','grid.csv.gz','leaders.csv','events.csv.gz','injections.csv','controls.csv','SEARCH.md']
    h={k:sha((OUT/k).read_bytes())for k in names}
    pin(OUT/'search_sha256.json',(json.dumps(dict(design=digest,products=h),indent=2)+'\n').encode())
    print('\n'.join(text))


if __name__=='__main__':main(sys.argv[1])
