"""End-to-end science replay from frozen metadata for both MEarth test families."""
from me_replay import *
REG=M/'extra/registration.json'
XHASH='b49a8e6209f6269646a1732c116db17731ebd3ac521fc5bf4e7b6fbf8d85389e'
def check_extension():
    if digest(HERE/REG)!=XHASH:raise ValueError('supplemental lock')
    seal=json.loads((HERE/REG).read_bytes())
    for n,h in seal['files'].items():
        if not(HERE/n).resolve().is_relative_to(HERE)or digest(HERE/n)!=h:raise ValueError(n)
    return seal
def reforecast():
    from me_refine import stack,component,fit,series,controls
    from me_fetch import getcsv,write
    from mx_plan import eligible
    from me_filter import ephemerides
    from collections import defaultdict,Counter
    blocked={x['tic']for x in getcsv('derived/forecast.csv')}
    for x in getcsv('component_pairs.csv'):
        if x['first']in blocked:blocked.add(x['second'])
        if x['second']in blocked:blocked.add(x['first'])
    byid=defaultdict(list);windows=defaultdict(list)
    for r in getcsv('derived/quality.csv.gz'):
        if r['quality']=='1'and r['tic']not in blocked:byid[r['tic']].append(r)
    for slot in getcsv('extra/inventory.csv'):windows[slot['tic']].append(slot)
    out=[]
    for tic,rows in byid.items():
        if not windows[tic]:continue
        tm=rows[0]['tm'];x=stack(tm);mods=[component(x,j)for j in [False,True]]
        for row in rows:
            r=fit(tm,mods,dict(which=f"EX{len(out)+1:03d}",**row))
            checks=Counter()
            for u in windows[tic]:
                t=float(u['rough_bjd'])
                e=ephemerides(r,dict(start_bjd=t,end_bjd=t+26.),0.)
                checks[u['method']]+=sum(sg<=.7*r['hour']for i,tc,sg,nb in e)
            tces=[float(x['period'])for x in getcsv('derived/tces.csv')if x['tic']==tic]
            close=int(any(abs(r['period']*j/q/i-1.)<.003 for q in tces for j in range(1,7)for i in range(1,7)))
            out.append(dict(**r,nsec=len(windows[tic]),n2=checks['2min'],nffi=checks['ffi'],ntce=len(tces),public_harmonic=close))
    write('extra/nominal.csv',out)
    control=next(q for q in controls()if q['tic']=='410153553')
    control['which']='QCAL'
    forecasts=[{k:x[k]for k in control}for x in eligible(out)]+[control]
    write('extra/forecast.csv',forecasts);epochs=[]
    for r in forecasts:
        n,tt,sigs=series(r)
        for i,tc,sg in zip(n,tt,sigs):
            epochs.append(dict(which=r['which'],cycle=i,BJD_TDB=tc,sigma_day=sg,usable=int(sg*24.<=.7*float(r['hour']))))
    write('extra/epochs.csv.gz',epochs)
    for f in ['nominal.csv','forecast.csv','epochs.csv.gz']:
        path=M/'extra'/f;compare(path);restore(path)
def extended(local):
    import mx_tess,mx_filter,numpy as np
    copy_local(local,M/'extra_tess')
    mx_tess.prepare(XHASH);q=M/'extra_test'
    compare(q/'receipt.csv.gz',('first','received','url','extracted_sha256'))
    mx_filter.trial(XHASH)
    for f in ['events.csv.gz','outcomes.csv','masklog.csv','first_combined.csv']:compare(q/f)
    vec=lambda p:np.frombuffer(gzip.decompress(p.read_bytes()),dtype='<f8')
    f=q/'combined.f8.gz'
    np.testing.assert_allclose(vec(HERE/f),vec(f),rtol=1.e-8,atol=1.e-7)
    print('replayed combined rotations',len(vec(f)),flush=True)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',type=Path,help='directory containing complete mearth/input, mearth/tess and mearth/extra_tess')
    parser.add_argument('--part',choices=['all','discovery','test','audit'],default='all')
    a=parser.parse_args();local=a.local.resolve()if a.local else None
    if not __debug__:raise RuntimeError('Python assertions required')
    os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',NUMBA_NUM_THREADS='1')
    seal=code_and_files();bonus=check_extension();origin=Path.cwd()
    with tempfile.TemporaryDirectory(dir=HERE,prefix='.mx-replay-')as tmp:
        try:
            root=Path(tmp);os.chdir(root)
            os.environ.update(TMPDIR=tmp,XDG_CACHE_HOME=tmp,MPLCONFIGDIR=tmp,CLANG_MODULE_CACHE_PATH=tmp)
            tempfile.tempdir=tmp
            for filename in set(seal['files'])|set(bonus['files'])|{str(REG)}:
                f=Path(filename);f.parent.mkdir(exist_ok=True,parents=True);restore(f)
            from mx_tess import guard
            from mx_registration import selftest
            from me_selftest import selftest as firsttest
            guard(XHASH);firsttest();selftest()
            if a.part in ('all','discovery'):
                discover(local,seal);reforecast()
            guard(XHASH)
            if a.part in ('all','test'):
                validate(local)
                for n in bonus['files']:
                    if n.startswith('mearth/test/'):restore(Path(n))
                extended(local)
            print('verified',a.part,'combined',XHASH,'committed files',len(set(seal['files'])|set(bonus['files'])|{str(REG)}),flush=True)
        finally:os.chdir(origin)
if __name__=='__main__':main()
