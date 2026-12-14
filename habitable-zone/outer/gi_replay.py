"""Isolated replay of GI discovery exposures and both timing paths."""
import argparse,sys,subprocess,tempfile,os,shutil,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent;os.chdir(ROOT)
for k in ['OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[k]='1'
from gi_fit import *
from tx_replay import compare
def check():
    code=LOCK;files=json.loads(Path('gi_manifest.json').read_bytes())['files']
    for n,ds in files.items():
        if not Path(n).resolve().is_relative_to(ROOT)or sha(n)!=ds:raise ValueError(n)
    ok=verify_gi(code);seen=read(G/'receipts.csv');assert len(seen)==len(ok)
    assert {(x['tic'],x['sector'])for x in seen}==set(ok)
    assert all(int(x['n'])>0 and len(x['archive_sha256'])==len(x['array_sha256'])==64 for x in seen)
    print('verified',len(files),'digests',len(ok),'discovery sectors',sum(int(x['n'])for x in seen),'cadences',flush=True)
    return files,ok,seen
def link_inputs(w,ok,seen,src):
    (w/G/'cadence').mkdir()
    for q in seen:
        r=ok[q['tic'],q['sector']];f=target(r);meta=src/f.with_suffix('.json')
        d=json.loads(meta.read_bytes())
        for k,v in q.items():
            if str(d[k])!=v:raise ValueError((q['tic'],q['sector'],k))
        os.link(meta,w/f.with_suffix('.json'))
        if int(q['local']):
            if H is None:raise ValueError('set HIST to source for historical extractions')
            rel=Path(r['cache']);path=H/rel
            if not path.resolve().is_relative_to(H.resolve())or sha(path)!=r['extracted_sha256']:raise ValueError(rel)
            dest=w/'history'/rel;dest.parent.mkdir(exist_ok=True,parents=True);os.link(path,dest)
        else:
            if sha(src/f)!=q['cached_sha256']:raise ValueError(f)
            os.link(src/f,w/f)
    print('verified local raw input',len(ok),flush=True)
def run():
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['verify','local','public'],default='verify');p.add_argument('--local',type=Path)
    a=p.parse_args();files,ok,receipts=check()
    if a.mode=='verify':return
    with tempfile.TemporaryDirectory(prefix='.gi-replay-',dir=ROOT)as dest:
        w=Path(dest)
        for n in files:
            f=w/n;f.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(ROOT/n,f)
        env=dict(os.environ,HIST=str(w/'history'),TMPDIR=str(w),CLANG_MODULE_CACHE_PATH=str(w),MPLCONFIGDIR=str(w),PYTHONDONTWRITEBYTECODE='1',XDG_CACHE_HOME=str(w))
        def invoke(args):
            z=subprocess.run([sys.executable,'-B',*args],cwd=w,env=env,text=True,capture_output=True)
            if z.returncode:print(z.stdout[-480:],z.stderr[-960:]);z.check_returncode()
        if a.mode=='local':link_inputs(w,ok,receipts,(a.local or ROOT.parent).resolve())
        else:
            invoke(['-c','import gi_integrity;gi_integrity.start("'+LOCK+'",True)'])
            invoke(['gi_retry.py'])
            new={(r['tic'],r['sector']):r for r in read(w/G/'receipts.csv')}
            if set(new)!=set(ok):raise ValueError('archive return keys')
            for x in receipts:
                y=new[x['tic'],x['sector']]
                for k in ['archive_sha256','array_sha256','n']:
                    if x[k]!=y[k]:raise ValueError((x['tic'],x['sector'],k))
                # Retain the original analysis contamination factor, which came from
                # catalogued headers for local high-level products.
                y['crowd']=x['crowd']
            write(w/G/'receipts.csv',list(new.values()))
        base=['fits.csv','events.csv.gz','timing.csv','alternates.csv','sparse.csv']
        stages=[('gi_fit.py',G,base),('gi_wide.py',G/'wide',base+['both_signs.csv.gz','inverted.csv.gz']),('gi_null.py',G/'wide',['shifted.csv']),('gi_scale.py',G,['scales.csv.gz'])]
        for script,prefix,outputs in stages:
            start=time.monotonic()
            for f in outputs:(w/prefix/f).unlink()
            invoke([script])
            for f in outputs:compare(w/prefix/f,ROOT/prefix/f)
            print('recomputed',script,len(outputs),'tables',round(time.monotonic()-start,1),'seconds',flush=True)
    print('PASS',a.mode,flush=True)
if __name__=='__main__':run()
