"""Verified replay of TX and the TT088 signed conjunction search from immutable inputs."""
import os,sys,subprocess,tempfile,shutil,argparse,json,time,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parent;os.chdir(ROOT)
for k in ['OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
from tt_roster import *
from tx_rank import X
TXCODE='e0f67bfc829b0e057ceb7adf560cf7a4f968d4f4343ca59206ccfbebb2789834'
TTCODE='18942328e357e6df79cdfdddc9af284404966e87ba6dc61501bfa849e42be776'
def verify_release():
    files=json.loads(Path('tx_manifest.json').read_bytes())['files']
    for f,s in files.items():
        assert Path(f).resolve().is_relative_to(ROOT)and sha(f)==s,f
    for p,h in [(X/'lock.json',TXCODE),(V/'lock.json',TTCODE)]:
        assert sha(p)==h
        for f,s in json.loads(p.read_bytes())['files'].items():assert files[f]==s,(f,s)
    rows=gzrows(X/'visits.csv.gz')+[r for r in gzrows(V/'visits.csv.gz')if r['tic']=='332477926']
    assert len(rows)==len({(r['tic'],r['sector'])for r in rows})==566
    for r in rows:assert r['role']=='discovery'and r['method']=='2min'and r['cache']and not Path(r['cache']).is_absolute()and '..'not in Path(r['cache']).parts
    print('verified',len(files),'digests and',len(rows),'discovery products',flush=True)
    return files,rows
def local_inputs(w,rows,local):
    for r in rows:
        path=Path(r['cache']);previous=r['origin']=='previous'
        src=(H if previous else local)/path;dest=(w/'history'if previous else w)/path
        if sha(src)!=r['extracted_sha256']:raise ValueError(path)
        dest.parent.mkdir(exist_ok=True,parents=True);os.link(src,dest)
    print('verified cache',len(rows),flush=True)
def remote_inputs(w,rows):
    from tt_fetch import download,array_hash
    prior={(r['tic'],r['sector']):r['array_sha256']for p in [V,X]for r in gzrows(p/'all.csv.gz')}
    folders=w/'reacquired';folders.mkdir()
    for r in rows:
        a,_=download(r);assert array_hash(a)==prior[r['tic'],r['sector']]
        np.savez_compressed(folders/(r['tic']+'_'+r['sector']+'.npz'),t=a[0],y=a[1],raw=a[2])
def reevaluate(script,args):
    import runpy
    if Path('reacquired').exists():
        import tt_fetch
        def cached(r):
            with np.load(Path('reacquired')/(r['tic']+'_'+r['sector']+'.npz'))as a:return a['t'],a['y'],a['raw']
        tt_fetch.known=cached
    sys.argv=[script]+args
    runpy.run_path(script,run_name='__main__')
def compare(p,q):
    if sha(p)==sha(q):return
    if p.suffix not in ('.csv','.gz'):raise ValueError('changed file '+str(q))
    load=gzrows if p.suffix=='.gz'else read
    x,y=load(p),load(q);assert len(x)==len(y),(p,len(x),len(y))
    for i,(a,b)in enumerate(zip(x,y)):
        assert a.keys()==b.keys()
        for k in a:
            if a[k]==b[k]:continue
            u,v=float(a[k]),float(b[k]);tol=2.e-8 if abs(v)>2400000 else 2.e-4+2.e-6*abs(v)
            assert abs(u-v)<tol,(p.name,i,k,u,v)
    print('numeric match within tolerance',p.name,flush=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--part',choices=['verify','all','tx','co'],default='verify');ap.add_argument('--local',type=Path)
    a=ap.parse_args();cfg,rows=verify_release()
    if a.part=='verify':return
    with tempfile.TemporaryDirectory(prefix='.tx-replay-',dir=ROOT)as path:
        w=Path(path)
        for f in cfg:
            (w/f).parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,w/f)
        inputs=[r for r in rows if a.part=='all'or (r['tic']=='332477926')==(a.part=='co')]
        if a.local:
            if H is None:raise ValueError('set HIST to the original local discovery checkout')
            local_inputs(w,inputs,a.local.resolve())
        else:remote_inputs(w,inputs)
        env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',HIST=str(w/'history'),TMPDIR=str(w),CLANG_MODULE_CACHE_PATH=str(w),XDG_CACHE_HOME=str(w),MPLCONFIGDIR=str(w))
        stages=[]
        if a.part in ('tx','all'):stages.extend([('tx_fit.py',['all.csv.gz','fits.csv','events.csv.gz','timing.csv','alternates.csv','sparse.csv']),('tx_6898_profile.py',['both.csv','gaps.csv']),('tx_pair.py',['pairs.csv','pair_times.csv']),('tx_pair_refine.py',['joint_pairs.csv','joint_times.csv']),('tx_pair3d.py',['pair3d.csv','pair3d_events.csv'])])
        if a.part in ('co','all'):stages.extend([('co_sweep.py',['best.csv','volume.csv','injected.csv']),('co_check.py',['events.csv','check.csv']),('co_phase.py',['conjunctions.csv'])])
        for script,pieces in stages:
            prefix=Path(script[:2]);files=[prefix/f for f in pieces]
            for f in files:(w/f).unlink()
            now=time.monotonic()
            z=subprocess.run([sys.executable,'-B','-c','import tx_replay,sys;tx_replay.reevaluate(sys.argv[1],sys.argv[2:])',script]+([TXCODE]if script=='tx_fit.py'else[]),env=env,cwd=w,capture_output=True,text=True)
            if z.returncode:print(z.stderr[-1300:]);z.check_returncode()
            for f in files:compare(w/f,ROOT/f)
            print('recomputed',script,len(files),'files',round(time.monotonic()-now,1),'s',flush=True)
    print('PASS',a.part,flush=True)
if __name__=='__main__':main()
