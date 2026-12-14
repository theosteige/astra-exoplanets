"""Create a metadata-only overlap ledger for the K2 external-recovery reanalysis.

Optional provenance rebuild. Replaying from the frozen tables needs no access
to any parallel study's workspace or data. Only publicly released catalogs,
target assignments and their angular overlap summaries enter the ranking.
"""
from pathlib import Path
import gzip
import io
import json
import sys
import numpy as np
import pandas as pd
import requests
from acquire import A, D, sha
from acquire_ext import ext_sample, LOCKS
from latek_candidates import guard_catalogs
from nearby_catalog import guard, prior_hits, pin

OUT = D/'precision'
SRC = D/'external'
TIMES = (-16., -.5, 0., 4., 10.)
OPTICS = ('adaptive optics','ao','lucky','lucky imaging','speckle')


def save(file, data):
    pin(OUT/file, data.to_csv(index=False, float_format='%.13g',lineterminator='\n').encode())


def table(path):
    return pd.read_csv(path,keep_default_na=False,dtype={'tid':str,'TIC ID':str,'Gaia':str,'epic':str})


def tic_catalog():
    receipts=json.loads((D/'tic_extension.json').read_bytes())
    values=[]
    for i,q in enumerate(receipts):
        raw=gzip.decompress((A/'extension'/f'tic_{i:02}.gz').read_bytes())
        assert sha(raw)==q['sha256']
        values += json.loads(raw)['data']
    df=pd.DataFrame(values)
    df['tid']=df.ID.astype(str)
    assert df.tid.is_unique
    return df


def ancillary(a):
    inventory=json.loads((D/'optics/source.json').read_bytes())
    raw=requests.get(inventory['url'],timeout=(12,60))
    raw.raise_for_status()
    if sha(raw.content)!=inventory['sha256']:
        raise ValueError('ExoFOP imaging catalog changed; retain the frozen sample.')
    im=pd.read_csv(io.BytesIO(raw.content),dtype=str)
    selected=im.loc[im['TIC ID'].isin(a.tid),inventory['columns']]
    save('imaging.csv',selected)
    inventory['selected']=len(selected)
    return inventory


def input_table():
    ext_sample('external')
    a=table(SRC/'sample.csv')
    tic=tic_catalog()
    k=tic[['tid','TWOMASS','GAIA','ra','dec','pmRA','pmDEC','plx','e_plx',
           'contratio','duplicate_id','disposition','lumclass','Kmag','Jmag']].copy()
    k=k.rename(columns={'pmRA':'pmra','pmDEC':'pmdec','GAIA':'tic_gaia'})
    k['tic_gaia']=k.tic_gaia.fillna('').astype(str)
    m=a.rename(columns={'ra':'ra_epic','dec':'dec_epic'}).merge(k,on='tid',validate='one_to_one',how='left')
    assert m.ra.notna().all() and m.dec.notna().all()
    m['sep_pm']=np.minimum.reduce([np.hypot((m.ra_epic-m.ra)*3600*np.cos(np.deg2rad(m.dec))-t*m.pmra.fillna(0)/1.e3,
                                              (m.dec_epic-m.dec)*3600-t*m.pmdec.fillna(0)/1.e3)for t in TIMES])
    save('tic.csv',m[['epic',*k.columns,'sep_pm']])
    return m


def geometry(m):
    import tess_stars2px as point
    x=m.ra+6.5*m.pmra.fillna(0)/(3.6e6*np.cos(np.deg2rad(m.dec)))
    y=m.dec+6.5*m.pmdec.fillna(0)/3.6e6
    g=point.tess_stars2px_function_entry(m.epic.astype(int).to_numpy(),x.to_numpy(),y.to_numpy())
    b=pd.DataFrame(dict(epic=g[0],sector=g[3],camera=g[4],ccd=g[5],col=g[6],row=g[7]))
    b=b[b.sector.between(1,110)&b.col.between(57,2081)&b.row.between(13,2037)]
    assert not b.duplicated(['epic','sector']).any()
    save('positions.csv',b)
    return dict(engine='tess-point',sha256=sha(Path(point.__file__).read_bytes()),mid_epoch=2022.5,
                sector_min=1,sector_max=110,rows=len(b),stars=int(b.epic.nunique()))


def active_rosters(root):
    for name,path,limit,columns in guard_catalogs(root,[root/'ffi2/roster.csv']):
        if name=='K2external':
            continue
        yield name,path,300. if not name.startswith('K2') else limit,columns
    for name,path in [('K2late',D/'latek/sample.csv'),('K2near',D/'nearby/sample.csv')]:
        yield name,path,105.,('epic','tid','Gaia','ra','dec')
    yield 'K2controls2',Path('findings/secondary/211904757/controls/members.csv'),105.,('epic',None,None,'ra','dec')
    for name,path in [('controls850',D/'optics/analog.csv'),('controls588',Path('findings/isolated/212621588/test_design/analog.csv'))]:
        yield name,path,105.,('epic','tid',None,'ra','dec')
    yield 'MEarth',root/'outer/mearth/active.csv.gz',300.,(None,None,None,'ra','dec')
    yield 'MEarthT',root/'outer/mearth/stars.csv.gz',300.,(None,'tic','source_id','ra','dec')
    yield 'outerLate',root/'outer/late/stars.csv',300.,(None,'tic',None,'ra','dec')
    yield 'outerCH',root/'outer/cheops/hosts.csv',300.,(None,'tic',None,'ra','dec')


def prepare(pre,root):
    import pyarrow as pa
    pa.set_cpu_count(1)
    pa.set_io_thread_count(1)
    OUT.mkdir(exist_ok=True)
    m=input_table()
    details=dict(parent=LOCKS['external'],raw_tic_receipts=sha((D/'tic_extension.json').read_bytes()),
                 imaging=ancillary(m),geometry=geometry(m),guards={})
    checks={'epic':m.epic}
    checks['public_index'],details['index']=prior_hits(m,pre/'ref',root/'refs')
    mask=np.zeros(len(m),bool)
    for name,path,limit,cols in active_rosters(root):
        cat=pd.read_csv(path,dtype=str,usecols=[k for k in cols if k],keep_default_na=False)
        sep,dup,bad=guard(m,cat,cols,limit,TIMES)
        checks[name+'_arcsec']=sep
        checks[name+'_ID']=dup
        mask|=bad
        details['guards'][name]=dict(limit=limit,n=len(cat),sha256=sha(path.read_bytes()))
        print(name,len(cat),int(bad.sum()),int(np.sum(~mask)),flush=True)
    path=pre/'results/ps_compact.csv'
    ps=pd.read_csv(path,dtype=str,keep_default_na=False)
    ps['gaia']=ps.gaia_dr3_id.str.split().str[-1]
    sep,dup,_=guard(m,ps,(None,'tic','gaia','ra','dec'),75.,TIMES)
    checks['PS_arcsec']=sep
    checks['PS_ID']=dup
    details['guards']['PS']=dict(limit=75.,n=len(ps),sha256=sha(path.read_bytes()))
    path=pre/'data/index/targets.parquet'
    meta=pd.read_parquet(path,columns=['tic','ra','dec','n','secmin','secmax'])
    q=m.merge(meta.assign(tid=meta.tic.astype(str))[['tid','n','secmin','secmax']],on='tid',validate='one_to_one')
    assert len(q)==len(m) and (q.TESS==q.n).all() and (q.first_tess==q.secmin).all() and (q.last_tess==q.secmax).all()
    ids={p.stem for folder in ['prep','lc','dv','tpf','focused','sparse']
         for p in (pre/'data'/folder).iterdir() if p.stem.isdigit()}
    y=meta[meta.tic.astype(str).isin(ids)].copy()
    sep,dup,bad=guard(m,y,(None,'tic',None,'ra','dec'),300.,(0.,4.,10.))
    dup|=m.tid.isin(ids).to_numpy()
    checks['prior_arcsec']=sep
    checks['prior_ID']=dup
    mask|=bad|dup
    details['guards']['prior']=dict(limit=300.,n=len(y),n_ids=len(ids),
        id_sha256=sha(('\n'.join(sorted(ids))+'\n').encode()),position_index_sha256=sha(path.read_bytes()))
    checks['geometric_exclusion']=mask
    save('guards.csv',pd.DataFrame(checks))
    pin(OUT/'sources.json',(json.dumps(details,indent=2)+'\n').encode())
    print('Remaining',int((~mask).sum()),'of',len(m),flush=True)


if __name__=='__main__':
    prepare(Path(sys.argv[1]),Path(sys.argv[2]))
