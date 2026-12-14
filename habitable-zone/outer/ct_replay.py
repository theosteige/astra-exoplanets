"""Isolated, digest-checked CT reproduction without test exposure access."""
from pathlib import Path
import argparse,tempfile,os,sys,shutil,subprocess,time
ROOT=Path(__file__).resolve().parent;os.chdir(ROOT)
for k in ['OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
from ct_local import *
from tx_replay import compare
def verify_ct():
    files=json.loads(Path('ct_manifest.json').read_bytes())['files']
    for f,h in files.items():
        if not Path(f).resolve().is_relative_to(ROOT)or sha(f)!=h:raise ValueError(f)
    v=access(CTLOCK);raw=read(T/'samples.csv')
    if {(r['tic'],r['sector'])for r in v}!={(r['tic'],r['sector'])for r in raw}:raise ValueError('input mismatch')
    print('verified',len(files),'digests',len(v),'discovery products',sum(int(r['n'])for r in raw),'cadences',flush=True)
    return files,v,{(r['tic'],r['sector']):r for r in raw}
def collect(path,src,v,hashes):
    for r in v:
        t,q=r['tic'],r['sector'];key=(t,q)
        if src is not None:
            old=r['origin']=='previous';area=H if old else src
            if area is None:raise ValueError('supply HIST for TT1 controls')
            origin=area/r['cache']
            if not origin.resolve().is_relative_to(area.resolve())or sha(origin)!=r['extracted_sha256']:raise ValueError('extraction changed')
            d=(path/'history'if old else path)/r['cache'];d.parent.mkdir(exist_ok=True,parents=True);os.link(origin,d)
        else:
            a,_=download(r)
            if array_hash(a)!=hashes[key]['array_sha256']:raise ValueError('archive payload changed')
            d=path/'reacquired';d.mkdir(exist_ok=True)
            np.savez_compressed(d/(t+'_'+q+'.npz'),t=a[0],f=a[1],s=a[2])
    print('verified raw inputs',len(v),flush=True)
def execute(script):
    import runpy
    if Path('reacquired').is_dir():
        import ct_fit
        def source(r):
            with np.load(Path('reacquired')/(r['tic']+'_'+r['sector']+'.npz'))as z:return z['t'],z['f'],z['s']
        ct_fit.read_arrays=source
        ct_fit.known=source
    if script=='ct_fit.py':
        import ct_fit
        return ct_fit.run(CTLOCK)
    runpy.run_path(script,run_name='__main__')
def replay():
    a=argparse.ArgumentParser();a.add_argument('--mode',choices=['verify','local','public'],default='verify');a.add_argument('--local',type=Path);ns=a.parse_args()
    files,vis,raw=verify_ct()
    if ns.mode=='verify':return
    with tempfile.TemporaryDirectory(prefix='.ct-replay-',dir=ROOT)as tmp:
        w=Path(tmp)
        for f in files:
            p=w/f;p.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(ROOT/f,p)
        collect(w,(ns.local or ROOT.parent).resolve()if ns.mode=='local'else None,vis,raw)
        e=dict(os.environ,HIST=str(w/'history'),PYTHONDONTWRITEBYTECODE='1',XDG_CACHE_HOME=str(w),TMPDIR=str(w),MPLCONFIGDIR=str(w))
        base=['signed.csv','signed_events.csv.gz','fits.csv','events.csv.gz','timing.csv','alternates.csv','sparse.csv']
        for p,script,extra in [(T,'ct_fit.py','samples.csv'),(T/'recentered','ct_local.py','grid.csv')]:
            start=time.monotonic();outs=base+[extra]
            for f in outs:(w/p/f).unlink()
            command=[sys.executable,'-B','-c','import ct_replay,sys;ct_replay.execute(sys.argv[1])',script]
            z=subprocess.run(command,cwd=w,env=e,capture_output=True,text=True)
            if z.returncode:print(z.stderr[-1000:]);z.check_returncode()
            for f in outs:compare(w/p/f,ROOT/p/f)
            print('recomputed',script,len(outs),'tables',round(time.monotonic()-start,1),'seconds',flush=True)
    print('PASS',ns.mode,flush=True)
if __name__=='__main__':replay()
