"""Manage local scratch copies of SPOC star products created by lightcurves.py.
Only regenerate archived extractions exactly matching both original hashes.
Keep exact URLs, primary products' checksums, preparation and science results.
"""
from lightcurves import *
import datetime as dt
def pathinfo(path):
    h=json.loads(path.with_suffix('.json').read_bytes())
    assert h['TICID']==int(path.parent.name) and h['SECTOR']==int(path.stem)
    assert h['archive_url'] in links(h['TICID'],h['SECTOR'],h['file'])
    assert len(h['extracted_sha256'])==len(h['archive_sha256'])==64
    assert float(h['time'])>dt.datetime(2026,12,13,6,0,tzinfo=dt.timezone.utc).timestamp()
    return h
def restore(p,test=False):
    h=pathinfo(p)
    v,f=readproduct((h['TICID'],h['SECTOR'],h['file']))
    assert f['archive_sha256']==h['archive_sha256']
    a=io.BytesIO();np.savez_compressed(a,**v)
    assert sha(a.getvalue())==h['extracted_sha256']
    if not test and not p.exists():save(p,a.getvalue())
    print('verified',p,'dry' if test else 'saved',flush=True)
def getlist():
    s=pd.read_csv('results/transit_hosts.csv')
    z=pd.read_parquet('results/main_metrics.parquet')
    b=z[z.tic.isin(s.tic)&(z.sign>0)&(z.nsec2>=2)&(z.nevt>=3)&(z.opp<=9.)&(z.dr.between(.38,1.65))&(z.chi<3.)&(z.smin>0)]
    keep=set(b[b.z>=6.1].tic)
    keep|=set(pd.read_csv('results/sparse_red.csv').tic)
    keep|={int(a.name)for folder in ('data/sparse','data/tpf')for a in Path(folder).iterdir() if a.is_dir()and a.name.isnumeric()}
    keep|={164767175,197591675,197591673,123664207,316937669,316937670}
    for t in s.tic.values:
        if any(f'{t:d}' in p.read_text()for p in Path('reports').glob('*.md')):keep.add(int(t))
    candidates=[int(k)for k in s.tic.iloc[:730]if k not in keep]
    paths=[]
    for k in candidates:
        if not Path(f'data/prep/{k}.npz').is_file():continue
        if not Path(f'results/periods/main/{k}.csv').is_file():continue
        for path in (CURVE/str(k)).glob('*.npz'):
            if path.is_symlink()or path.parent.is_symlink():continue
            hdr=pathinfo(path)
            paths.append(dict(tic=k,sector=int(path.stem),file=str(path),size=path.stat().st_size,archive_url=hdr['archive_url'],
                 archive_sha256=hdr['archive_sha256'],extracted_sha256=hdr['extracted_sha256']))
    df=pd.DataFrame(paths)
    print('potential cached targets',len(candidates),len(df),flush=True)
    if len(df):
        print(df.tic.nunique(),round(df['size'].sum()/1024**3,3),'GiB')
    return df
if __name__=='__main__':
    if sys.argv[1]=='restore':
        for item in sys.argv[2:]:
            for p in sorted((CURVE/str(int(item))).glob('*.json')):
                if not p.with_suffix('.npz').exists():restore(p.with_suffix('.npz'))
    if sys.argv[1] in ['check','recycle']:
        df=getlist()
        assert len(df)>3
        for j in [0,len(df)//2,len(df)-1]:restore(Path(df.iloc[j].file),test=True)
        if sys.argv[1]=='recycle':
            dest=Path('data/index/refetch_products.csv')
            assert not dest.exists()
            df.to_csv(dest,index=False)
            for row in df.itertuples():
                p=Path(row.file)
                h=pathinfo(p)
                assert h['extracted_sha256']==sha(p.read_bytes())==row.extracted_sha256
                assert p.resolve().parent.parent==CURVE.resolve()
                p.unlink()
            print('finished',len(df),'recoverable extractions')
