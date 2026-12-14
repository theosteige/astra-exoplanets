"""Rebuild the EPIC 211904757 post-recovery tests in an isolated directory.

Run after run_211904757.py in k2/ for a full re-analysis. This driver only
uses its published clock and measured event windows. Pass --fetch to retrieve
missing products, --cache to reuse an existing archive root and --all for the
posterior simulations and pixel-level RVS tests. Existing evidence stays intact.
"""
from epic211_archive import *
import argparse,tempfile,shutil,os,subprocess
import epic211_pull as pull
from importlib.metadata import version
NEED=['asassn/gaia.json','asassn/gaia_phot.json','asassn/lc.json','irsa/ztf.csv',
      'esa/all_source_rvs.csv','esa/all_source_flags.csv','esa/ap_rvs.csv','esa/ap_xp.csv','lamost/cone.vot','sed/apass.vot','sed/sdss_r.vot']
NEED.extend(f'lamost/{oid}.fits'for oid in [627806052,714406052,980002189,995602189])
def receipts(cache,fetch):
    q=check()
    receipt=json.loads((R/'receipts.json').read_bytes())
    pull.SRC=cache/'external_pixels/211904757/extra'
    for name in NEED:
        r=receipt[name+'.meta']
        assert r['start']>q['utc']and r['forecast']==sha(PLAN)
        p=pull.SRC/name
        if not p.is_file()and not fetch:raise FileNotFoundError(f'{p} use --fetch for missing archives')
        if not p.is_file():pull.get(name,*r['request'],timeout=150)
        m=json.loads(p.with_suffix(p.suffix+'.meta').read_bytes())
        assert m['forecast']==r['forecast']and m['start']>q['utc']and m['request']==r['request']
        assert p.is_file()and m['sha256']==sha(p)==r['sha256'],f'Archive content changed for {p}'
    tess=json.loads((R/'tess.json').read_bytes())
    for name,r in tess['receipts'].items():
        p=cache/'external_pixels/211904757/tess'/(name+'.npz')
        if not p.is_file():
            if fetch:continue
            raise FileNotFoundError(p)
        with np.load(p) as a:rc=json.loads(a['meta'].tobytes())
        assert rc['plan']==sha(PLAN)and rc['sha256']==r['sha256']and str(rc['TICID'])==name
    print(len(NEED),'archive response hashes verified, light curves checked by instrument identity and archive receipt',flush=True)
def probe(dest,cache,fetch,alltests):
    receipts(cache,fetch)
    for folder in [K2,TOP/'src',TOP/'provenance/fields/epic211904757']:
        d=dest/folder.relative_to(TOP)
        if folder==TOP/'src':
            d.mkdir(exist_ok=True,parents=True)
            for f in folder.glob('*.py'):shutil.copyfile(f,d/f.name)
        else:shutil.copytree(folder,d)
    local=dest/R.relative_to(TOP)
    local.mkdir(parents=True)
    for name in ('protocol.md','calendar.csv','prediction.json','prediction.sha256','tess.json'):
        shutil.copyfile(R/name,local/name)
    # The existing TESS receipt is read before any source request and checked
    # verbatim during the regenerated test. It is never used to fit a parameter.
    (dest/'external_pixels').symlink_to(cache/'external_pixels',target_is_directory=True)
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(dest/'mpl'),OMP_NUM_THREADS='1',
       MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OPENBLAS_NUM_THREADS='1',BLIS_NUM_THREADS='1')
    def call(name,*args):
        print('Running',name,*args,flush=True)
        cmd=[sys.executable,'-u',name,*args]
        subprocess.run(cmd,cwd=dest,env=env,check=True)
    def run(label,*a):call('src/epic211_'+label+'.py',*a)
    for lab in ['rv','profiles','ground','tess','stellar']:run(lab)
    run('physics','compare')
    if alltests:
        run('physics','chains')
        rv=TOP/'rvs211'
        for f,h in json.loads((rv/'release_hashes.json').read_bytes()).items():
            assert sha(rv/f)==h,f
            if f.split('/')[0] in ['results','figures']:continue
            p=dest/'rvs211'/f
            p.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(rv/f,p)
        call('rvs211/analyze_rvs.py')
    items={}
    extensions=['.csv','.json']
    for d in [local,local.parent/'physical',dest/'rvs211/results']:
        for f in sorted(d.glob('*')):
            if f.suffix not in extensions or f.name=='prediction.json'or f.name=='calendar.csv':continue
            k=str(f.relative_to(dest))
            exp=TOP/k
            items[k]=dict(expected=sha(exp),result=sha(f))
            if items[k]['expected']!=items[k]['result']:print('MISMATCH',k,flush=True)
    expected={R/f for f in ['rv_fit.csv','lamost_rv.csv','gaia_rv.csv','lamost_chunks.csv','lamost_relative.csv',
        'ASASSN_offsets.csv','ASASSN_epochs.csv','ZTF_offsets.csv','ZTF_epochs.csv','sparse.json','tess.json']}
    expected.update(BASE/'physical'/s for s in ['bolometric.csv','stellar_inputs.json','comparison.csv'])
    if alltests:
        for case in ['circular','speed','diluted','without_01']:
            expected.update(BASE/'physical'/(case+'_'+k)for k in ['draws.csv','summary.csv','quality.json'])
        expected.update(rv/'results'/s for s in ['epoch_rvs_comparison.csv','joint_2d_sensitivity.csv',
            'per_epoch_linear_fits.csv','rvs_analysis_summary.json','sb2_2d_grid_2P.csv','sb2_twin_profile.csv'])
    assert set(items)=={str(p.relative_to(TOP))for p in expected},set(items)^{str(p.relative_to(TOP))for p in expected}
    result=dict(forecast=sha(PLAN),complete_post_recovery=alltests,
      versions={n:version(n)for n in ['numpy','pandas','scipy','astropy','emcee','batman-package']},
      outputs=items)
    assert all(x['expected']==x['result']for x in items.values())
    return result
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--cache',type=Path,default=Path.cwd())
    ap.add_argument('--fetch',action='store_true')
    ap.add_argument('--all',action='store_true')
    ap.add_argument('--record',type=Path)
    args=ap.parse_args()
    with tempfile.TemporaryDirectory(prefix='replay211_')as tmp:
        r=probe(Path(tmp),args.cache.resolve(),args.fetch,args.all)
        print('Exact outputs',len(r['outputs']),flush=True)
        if args.record:put(args.record,emit(r))
