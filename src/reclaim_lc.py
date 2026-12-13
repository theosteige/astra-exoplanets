"""Thin only this run's reproducible, non-candidate temporary downloads.

Never discards their binned inputs, metadata or fingerprints. Restore recreates
the exact cache. Per-visit code already fetches and verifies missing curves.
"""
from lightcurves import *
M=Path('data/manifests/temporary_cache.csv')
def inventory():
    root=Path('data/lc')
    surveyed=set(map(int,pd.read_csv('results/visits.csv').tic))
    for p in Path('results/short_check').glob('*.csv'):
        x=pd.read_csv(p)
        if 'tic' in x:surveyed.update(map(int,x.tic))
    for base in ['data/focused','data/tpf','data/validation','data/sparse','results/focused']:
        surveyed.update(int(p.name)for p in Path(base).iterdir()if p.name.isdigit())
    surveyed.update({164767175,197591675,279401333,321805583,356158613,117938087,28116365,80682484,63698669,304142124})
    allstars=set(pd.read_csv('results/search_cohorts.csv').tic)
    stars=set(pd.read_csv('results/search_cohorts.csv').query('batch=="hosts"').tic)
    ps=[]
    for d in sorted(root.iterdir()):
        if not d.name.isdigit()or d.is_symlink():continue
        t=int(d.name)
        if t in surveyed or (t in allstars and t not in stars):continue
        if not Path(f'data/prep/{t}.npz').exists():continue
        for p in sorted(d.glob('*.npz')):
            if p.is_symlink()or not p.stem.isdigit():continue
            v=json.loads(p.with_suffix('.json').read_bytes())
            if v['time']<1797147111:continue
            k=int(p.stem)
            assert p==cache(t,k) and p.resolve()==Path.cwd()/p and v['TICID']==t and v['SECTOR']==k
            assert v['archive_url'] in links(t,k,v['file'])
            assert sha(p.read_bytes())==v['extracted_sha256']
            ps.append([t,k,v['file'],v['archive_sha256'],v['extracted_sha256'],p.stat().st_size])
    z=pd.DataFrame(ps,columns=['tic','sec','file','archive','extracted','nbytes'])
    if not len(z):raise ValueError()
    print(len(z),z.nbytes.sum()/2**30)
    return z
def recover(r,test=False):
    dst=cache(r.tic,r.sec)
    if not test and dst.is_file():return
    a,h=readproduct((r.tic,r.sec,r.file));out=io.BytesIO();np.savez_compressed(out,**a)
    assert sha(out.getvalue())==r.extracted and h['archive_sha256']==r.archive
    if test:
        assert dst.read_bytes()==out.getvalue()
        print('re-fetch OK',r.tic,r.sec)
    elif not dst.exists():save(dst,out.getvalue())
def release():
    assert not M.exists()
    z=inventory()
    for r in z.sample(n=6,random_state=148185).itertuples():recover(r,True)
    save(M,z.to_csv(index=False).encode())
    for r in z.itertuples():
        p=cache(r.tic,r.sec)
        assert sha(p.read_bytes())==r.extracted and p.with_suffix('.json').exists()
        p.unlink()
    print('Available',disk_usage('.').free/2**30)
def restore(tics=()):
    d=pd.read_csv(M)
    if tics:d=d[d.tic.isin(tics)]
    print(parallel(recover,list(d.itertuples()),2))
if __name__=='__main__':
    if sys.argv[1]=='release':release()
    elif sys.argv[1]=='restore':restore([int(t)for t in sys.argv[2:]])
    else:inventory()
