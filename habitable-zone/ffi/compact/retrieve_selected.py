"""Replay the selected full-frame targets from MAST or a local extraction cache.
Requires Python 3.12, NumPy, SciPy, pandas, Astropy, requests, and a C++17 compiler.
Run from any directory. All generated binaries and photometry are temporary.
"""
import argparse,hashlib,json,io,os,shutil,sys,subprocess,tempfile,datetime,time
from pathlib import Path
from types import SimpleNamespace
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
import numpy as np
ROOT=Path(__file__).resolve().parent
def filehash(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):return json.loads(Path(p).read_text())
def arrhash(fl,quality):
    h=hashlib.sha256()
    for x in (np.asarray(fl,dtype='<f4'),np.asarray(quality,dtype='<i4')):h.update(x.tobytes(order='C'))
    return h.hexdigest()
def check(name,a,b,atol=2.e-6,rtol=3.e-5):
    if not np.isclose(a,b,rtol=rtol,atol=atol,equal_nan=True):raise ValueError(f'{name}: calculated {a}, expected {b}')
def compile_all():
    for name in ('matcher','profile_kernel','phase_grid'):
        flag=['-dynamiclib']if sys.platform=='darwin'else['-fPIC','-shared']
        subprocess.run([os.getenv('CXX','c++'),'-O3','-ffast-math','-std=c++17',*flag,str(ROOT/(name+'.cpp')),'-o',name+'.so'],check=True)
def train_files(item,cache):
    import gettrain as gt
    g=item['star']['source_id'];dest=Path('train')/f'{g}.npz';doc=item['training']
    assert min(map(int,doc['sectors']))>=1 and max(map(int,doc['sectors']))<=55
    if cache is not None:
        original=cache/dest
        assert filehash(original)==doc['extraction_sha256']
        dest.symlink_to(original)
    else:
        data={}
        for key,rec in doc['sectors'].items():
            sec=int(key);hdr=rec['header'];cam=hdr['CAMERA'];ccd=hdr['CCD']
            origin=gt.url(g,sec,cam,ccd)
            assert rec['url']in (origin,origin.replace('https://archive.stsci.edu/hlsps/tglc/','https://stpubdata.s3.amazonaws.com/mast/hlsp/tglc/'))
            z=gt.sessions().get(rec['url'],timeout=(15,90));z.raise_for_status()
            if gt.sha_b(z.content)!=rec['sha256']:raise ValueError('TGLC version changed: '+rec['url'])
            arr,m=gt.parse(z.content,g,sec,cam,ccd)
            assert str(m['TICID'])==str(item['stats']['tic'])
            data[key]=arr
        np.savez_compressed(dest,**data)
        # FITS SHA-256 is authoritative. NPZ byte streams can vary across zlib versions.
        doc['extraction_sha256']=filehash(dest)
    dest.with_suffix('.json').write_text(json.dumps(doc))
def later_files(g,d,records,cache):
    import extract
    for key,original in records.items():
        sec=int(key);assert sec>=56
        file=Path(f'heldout/{g}_s{sec:03d}.npz')
        if cache is not None:
            assert filehash(cache/file)==original['extracted_sha256']
            file.symlink_to(cache/file)
            file.with_suffix('.json').write_text(json.dumps(original))
        else:
            for attempt in range(3):
                try:extract.fetch(g,sec,d);break
                except Exception as err:
                    if attempt==2:raise
                    print('Retry',sec,repr(err)[:125],flush=True);time.sleep(2+2*attempt)
        receipt=load(file.with_suffix('.json'))
        assert receipt['url']==original['url']
        with np.load(file)as arr:
            assert arrhash(arr['flux'],arr['quality'])==original['pixels_sha256'],'TESSCut pixel content changed'
            check('center x',float(arr['x']),original['x']);check('center y',float(arr['y']),original['y'])
            check('start TDB',np.nanmin(arr['t']),original['start'],2.e-7,0)
            check('end TDB',np.nanmax(arr['t']),original['end'],2.e-7,0)
        # A fresh TESSCut ZIP can have a different creation date. Compare samples above.
def run(item,cache):
    import search as s,fast,refine as r
    from clock_metrics import phases,read_nonempty,integrated
    star=SimpleNamespace(**item['star']);g=star.source_id;tic=item['stats']['tic']
    for name,row in item['predictions'].items():
        path=ROOT/'predictions'/name;assert filehash(path)==row['sha256']
        shutil.copyfile(path,Path('predictions')/name)
    d=load(f'predictions/{g}.json');stamp=max(v['utc']for v in item['predictions'].values())
    assert min(v['request_utc']for v in item['later'].values())>stamp
    print('TIC',tic,'training sectors',len(item['training']['sectors']),'held-out sectors',len(item['later']),flush=True)
    train_files(item,cache)
    s.find=fast.quick if item['short_seeds']else fast.BASE
    # The target list is already fixed. Recompute both signs on the archived search grid.
    stat,peaks=s.scan(star,set(),set())
    for key in ('dim_rank','dim_z','dim_period','bright_rank','bright_z','bright_period'):check(key,stat[key],item['stats'][key])
    seed=item['profile']['seed']
    source=next((p for p in peaks if p['sign']==1 and abs(p['period']-seed['period'])<1.e-7 and abs(p['epoch']-seed['epoch'])<1.e-7),None)
    if source is None:print('Seed selected after nuisance correction; using the archived seed',flush=True)
    fit,events=r.signs(g,seed)
    for key in ('epoch','period','dur','depth','z','ap_z','psf_z','drop','parity'):
        check(key,fit[key],item['profile']['profile'][key],2.e-5,2.e-5)
    assert abs(fit['epoch']-d['t0_btjd'])<2.e-5 and abs(fit['period']-d['period_days'])<2.e-6
    print('Search',len(peaks),'selected period',fit['period'],'training events',len(events),'z',fit['z'],flush=True)
    later_files(g,d,item['later'],cache)
    secs=[int(q['sector'])for q in d['test']]
    result=item['results']['test']
    excluded=result.get('diagnostic_excluded',result.get('predeclared_unusable',[]))
    if excluded:
        if 'diagnostic_excluded'in result:
            assert result['protocol_status']=='not_evaluable' and excluded=={272316378:[69],284891295:[74]}[int(tic)]
        else:assert result['predeclared_unusable']==excluded
        for sec in excluded:
            assert sec in secs
            try:read_nonempty(g,[sec])
            except ValueError as exc:assert str(exc)=='nonpositive baseline'
            else:raise ValueError('Expected nonpositive baseline was not reproduced')
        if 'diagnostic_excluded'in result:print('DIAGNOSTIC ONLY. The original test was unevaluable. Invalid median aperture normalization in',excluded,flush=True)
        else:print('PREDECLARED. Invalid median aperture normalization in',excluded,flush=True)
    rows,empty=read_nonempty(g,[sec for sec in secs if sec not in excluded]);grid=phases(rows)
    def folded(ep,p,dur,sgn=1,minimum=1):
        w=r.windows(rows,ep,p,dur,sgn);assert w is not None
        visits=r.visits(w,[0.,0.,dur,.1]);stats=r.pack(visits)
        edge=4*dur/24;off=np.linspace(edge,p-edge,1024)
        a,b,n=grid(ep,p,dur,sgn,off/p)
        use=(b>0)&(n>=(2 if sgn==-1 else minimum))
        q=a[use]/np.sqrt(b[use]);sc=max(1.,s.mad(q));prank=(1+int((q>=stats['z']).sum()))/(1+len(q))
        z=stats['z']/sc;drop=stats['drop']/sc
        consistent=all(r.pack(f)['z']>0 for _,f in visits.groupby('sec'))
        passed=bool(len(visits)>=2 and z>=5 and drop>=2.5 and prank<.002 and -q.min()<stats['z'] and consistent)
        return dict(n=len(visits),depth=stats['depth'],err=stats['err'],z=stats['z'],z_corr=z,p=prank,passed=passed)
    ep,p,dur=d['t0_btjd'],d['period_days'],d['duration_hours']
    trial=folded(ep,p,dur);ref=item['results']['test']
    if 'covered_sector_requirement_met'in ref:
        q=r.visits(r.windows(rows,ep,p,dur),[0.,0.,dur,.1])
        assert bool(q.sec.nunique()>=2)==ref['covered_sector_requirement_met']
    for key,v in trial.items():check('primary '+key,v,ref[key],1.e-6)
    if 'opposite' in item['results']:
        ctrl=load(f'predictions/{g}.annex.json')['opposite']
        inv=folded(ctrl['t0_btjd'],ctrl['period_days'],ctrl['duration_hours'],-1)
        check('opposite z',inv['z'],item['results']['opposite']['z'])
        if 'adj'in item['results']['opposite']:check('inverted score',inv['z_corr'],item['results']['opposite']['adj'])
        print('Inverted z',inv['z_corr'],flush=True)
    if 'rival' in item['results']:
        rival=load(f'predictions/{g}.rival.json');k=rival['divisor']
        sig=np.array([grid(ep+j*p/k,p,dur,1,np.zeros(1)).ravel()for j in range(k)])
        for row,key in [(sig[1:].sum(axis=0),'extra'),(sig.sum(axis=0),'short')]:check('rival '+key,row[0]/np.sqrt(row[1]),item['results']['rival'][key]['z'])
        print('Additional cycles z',item['results']['rival']['extra']['z'],flush=True)
    if 'clock'in item['results']:
        clock=load(f'predictions/{g}.clock.json')['clock']
        metric,_=integrated(rows,clock);old=item['results']['clock']
        for key in ('nphase','score','passed','covered_mass','adj','drop','dsec','p'):
            if key in old:check('clock '+key,metric[key],old[key])
        print('Timing-integrated result',metric.get('adj'),metric['passed'],flush=True)
    if 'gaussian'in item['results']:
        ancillary=item['results']['gaussian']
        rows=[];omitted=[]
        for sec in secs:
            with np.load(Path('heldout')/f'{g}_s{sec:03d}.npz')as z:t,x,y,fl,qual,dt=[z[k]for k in ('t','x','y','flux','quality','dt')]
            good=(qual==0)&np.isfinite(t)&np.isfinite(fl).all(axis=(1,2))
            if not good.any():omitted.append(sec);continue
            fl=fl[good].astype('d');t=t[good];ii,jj=np.indices(fl.shape[1:]);u=jj-x;v=ii-y
            psf=np.exp(-.5*(u*u+v*v)/(.78*.78))
            A=np.array([psf,np.ones_like(psf),u,v]).reshape(4,-1).T
            weights=np.linalg.pinv(A)[0].reshape(psf.shape)
            sample=np.einsum('ijk,jk->i',fl,weights);base=float(np.median(sample))
            check('Gaussian baseline',base,ancillary['baselines'][str(sec)])
            if base<=0:omitted.append(sec);continue
            flux=1-sample/base
            rows.append((sec,t,flux,float(dt),s.sigstep(flux)))
        assert omitted==ancillary['omitted']
        if ancillary['score']:
            grid=phases(rows);companion=folded(ep,p,dur,minimum=2)
            for key in ('z','depth','err','n','z_corr'):
                check('Gaussian '+key,companion[key],ancillary['score']['adj' if key=='z_corr'else key])
            label='Retrospective'if ancillary['calibration']else'Predeclared'
            print(label,'Gaussian companion score',companion['z_corr'],'omitted',omitted,flush=True)
    print('REPRODUCED',tic,'n',trial['n'],'depth ppm',round(trial['depth']*1.e6,2),'noise-adjusted score',round(trial['z_corr'],4),'passed',trial['passed'],'empty',empty,flush=True)
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('tic',nargs='*',help='TIC identifiers, or all. Defaults to TOI-715 b.')
    ap.add_argument('--cache',type=Path,help='Existing archive cache containing train/ and heldout/. Omit for public downloads.')
    args=ap.parse_args();cache=args.cache.resolve() if args.cache else None
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split('  ',1);assert filehash(ROOT/name)==expected,'changed input '+name
    targets=load(ROOT/'targets.json');items=list(targets)if args.tic==['all']else args.tic or ['271971130']
    assert all(i in targets for i in items),list(targets)
    home=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='tess_selected_',dir=home)as tmp:
        try:
            os.chdir(tmp);compile_all()
            for tic in items:run(targets[tic],cache)
        finally:os.chdir(home)
if __name__=='__main__':main()
