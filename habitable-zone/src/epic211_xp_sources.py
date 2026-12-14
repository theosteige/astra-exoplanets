"""Retrieve only registered XP sources with official ESA byte ranges."""
import sys,json,time,hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import requests, numpy as np, pandas as pd,pyarrow as pa,pyarrow.parquet as pq
from epic211_archive import TOP,BASE,sha,emit,now,GID
from epic211_red_fetch import HERE,STORE,verify,LOCK
sys.path.insert(0,str(TOP/'ccd211'))
import fetch_epoch_image as archive
archive.PRODUCT_PREFIX='Gaia/gdr4/Golden_sample/XpEpochSpectrumGoldenSample'
OUT=BASE/'gaia_images/xp'
RAW=STORE/'independent_xp'
HOST=660995883467817472
PC=TOP/'cal211/positive_controls_master.csv'
PRED=TOP/'cal211/predicted_binary_geometry_vs_time.csv'
CONTROL=BASE/'gaia_images/control_catalog.csv'
FROZEN=TOP/'xp_learn'
PLAN=OUT/'freeze.sha256'
def roster():
    assert int(GID)==HOST and sha(HERE/'plan.sha256')==LOCK
    t=verify()
    assert t.index.is_unique and len(t)==243 and HOST not in t.index
    assert (t.case=='learn').sum()==156 and (t.case=='audit').sum()==87
    positive=pd.read_csv(PC,index_col='source_id')
    assert len(positive)==27 and positive.index.is_unique
    assert HOST not in positive.index and not set(t.index)&set(positive.index)
    host=pd.read_csv(CONTROL,index_col='source_id').loc[[HOST]]
    assert host.iloc[0]['case']=='target'
    return dict(learn=t[t.case=='learn'],audit=t[t.case=='audit'],pairs=positive,target=host)
def check():
    assert PLAN.is_file()
    for line in PLAN.read_text().splitlines():
        h,k=line.split(maxsplit=1)
        assert sha(TOP/k)==h,k
    return sha(PLAN)
def seal():
    assert not PLAN.exists()
    t=roster()
    d=[HERE/'plan.sha256',CONTROL,PC,PRED,OUT/'design.md',TOP/'src/epic211_xp_sources.py',
       TOP/'src/epic211_xp_test.py',TOP/'ccd211/fetch_epoch_image.py',FROZEN/'SHA256SUMS.txt',
       *[HERE/f'{j}_inputs.json'for j in ('EpochImage','XpEpochSpectrum')],
       *[TOP/'ultra211/data/filters'/('GAIA3_'+b+'.vot')for b in ('RP','BP')],
       *[TOP/'ultra211/results'/k for k in ('ucd_contrasts_mass_age.csv','btsettl_synth_bc_colors.csv','pyhammer_synth_colors.csv')],
       *sorted((TOP/'ultra211/data/spectra').glob('*.npz')),
       TOP/'cal211/SHA256SUMS.txt',
       *sorted((TOP/'ccd211/data').glob('target*parquet'))]
    for line in (FROZEN/'SHA256SUMS.txt').read_text().splitlines():
        h,k=line.split(maxsplit=1);f=FROZEN/k;assert sha(f)==h
        d.append(f)
    assert len([i for i in d if i.suffix=='.parquet'])==1
    PLAN.write_text(''.join(f'{sha(p)}  {p.relative_to(TOP)}\n'for p in sorted(set(d))))
    print(check(),len(d))
def pull(sid,group,session):
    t=roster()
    assert group in ('pairs','target') and sid in t[group].index
    lock=check()
    dest=RAW/f'{sid}.parquet'
    meta=OUT/f'{group}_{sid}.json'
    if dest.is_file() and meta.is_file():
        a=json.loads(meta.read_bytes())
        assert a['lock']==lock and a['sha256']==sha(dest)
        return a
    start=now();index={}
    reg,files=archive.list_region_files(session,archive.hp_prefix(sid))
    chosen,pf,rr,groups=archive.locate_file_and_rg(session,files,sid,index)
    assert len(groups)>0 and chosen['size']==rr.size
    pieces=[]
    for g in groups:
        data=archive.extract_source_rows_low_mem(pf,g,sid)
        if data is not None:pieces.append(data)
    assert pieces
    t=pa.concat_tables(pieces)
    assert np.all(t.column('source_id').to_numpy()==sid) and t.num_rows>0
    RAW.mkdir(exist_ok=True,parents=True)
    with TemporaryDirectory(dir=RAW)as d:
        p=Path(d)/'data.parquet'
        pq.write_table(t,p,compression='zstd')
        assert pq.ParquetFile(p).metadata.num_rows==t.num_rows
        a=dict(lock=lock,id=sid,group=group,utc_start=start,utc_end=now(),file=chosen,groups=groups,
               rows=t.num_rows,sha256=sha(p),ranges={k:z['rr'].range_log for k,z in index.items()})
        if meta.is_file():
            prior=json.loads(meta.read_bytes())
            assert a['sha256']==prior['sha256'] and a['file']['key']==prior['file']['key']
        else:meta.write_bytes(emit(a))
        p.replace(dest)
    return a
def acquire(group):
    check()
    if group=='target':
        assert (OUT/'audit_gates.json').is_file() and (OUT/'pairs_summary.json').is_file()
    ordered=roster()[group]
    session=requests.Session()
    session.headers['User-Agent']='archival-gaia-xp/1.0 (single sequential source)'
    fail={}
    for v in ordered.index:
        sid=int(v)
        for c in range(3):
            try:
                a=pull(sid,group,session)
                print(group,sid,a['rows'],sum(i['bytes']for q in a['ranges'].values()for i in q),flush=True)
                break
            except (requests.RequestException,RuntimeError,IOError,LookupError)as err:
                print(sid,c,str(err)[:110],flush=True);time.sleep(4*(c+1))
                if c==2:fail[str(sid)]=str(err)[:250]
    (OUT/f'{group}_errors.json').write_bytes(emit(fail))
if __name__=='__main__':
    if sys.argv[1]=='seal':seal()
    elif sys.argv[1]=='verify':print(check())
    else:acquire(sys.argv[1])
