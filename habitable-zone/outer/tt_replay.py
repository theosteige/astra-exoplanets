"""Verify first and second locks, acquire exact signed inputs or reuse local data,
then recompute discovery and held-out scores in isolated temporary workspaces.
"""
import argparse,csv,gzip,hashlib,io,json,math,os,shutil,subprocess,sys,tempfile,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
for key in ['OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS']:os.environ[key]='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
import numpy as np
from tt_ground_visibility import SECOND,COMMIT
from tt_ground_test import FORECAST,verify,RES,G,V,sha,read,gzrows
def audit():
    cfg=json.loads(Path('tt_manifest.json').read_bytes())
    for key,val in cfg['files'].items():
        assert Path(key).resolve().is_relative_to(ROOT)and sha(key)==val,key
    rows=verify(SECOND,COMMIT)
    complete=json.loads((RES/'completed.json').read_bytes())
    for key,val in complete['files'].items():assert sha(key)==val,key
    assert complete['second']==SECOND and complete['first']==FORECAST and complete['remote']==COMMIT
    receipts=read(RES/'receipts.csv');assert len(rows)==len(receipts)
    for r,m in zip(rows,receipts):
        assert r['fid']==m['fid']and r['url']==m['url'] and m['status']=='ok' and len(m['sha256'])==64
    forecast=gzrows(G/'predictions.csv.gz');assert len(forecast)==13012
    science=[q for q in forecast if q['id']=='TT088'];assert len(science)==8428
    assert all(abs(float(q['center_bjd'])-float(q['reference_bjd'])-float(q['offset_min'])/1440.)<1.e-9 for q in forecast)
    print('verified',len(cfg['files']),'items including 2 ground seals,',len(receipts),'receipts and',len(forecast),'forecasts',flush=True)
    return cfg
def compare(actual,expected):
    if sha(actual)==sha(expected):return
    if expected.suffix=='.npz':
        with np.load(actual)as x,np.load(expected)as y:
            assert sorted(x)==sorted(y)
            for k in x:np.testing.assert_allclose(x[k],y[k],rtol=2.e-6,atol=2.e-5)
        return
    if not (expected.name.endswith('.csv')or expected.name.endswith('.csv.gz')):raise ValueError(('changed',expected))
    parser=gzrows if expected.name.endswith('.gz')else read
    x,y=parser(actual),parser(expected);assert len(x)==len(y),(expected,len(x),len(y))
    for i,(r,s)in enumerate(zip(x,y)):
        assert r.keys()==s.keys(),(expected,i,'keys')
        for key in r:
            if r[key]==s[key]:continue
            a,b=float(r[key]),float(s[key]);tol=2.e-8 if ('bjd'in key.lower()or abs(b)>2450000)else 2.e-5
            assert abs(a-b)<=tol+(0 if abs(b)>2450000 else 2.e-6*abs(b)),(expected,i,key,a,b)
    print('tolerance match',expected.name,flush=True)
def execute(w,script,outputs,env):
    a=time.monotonic()
    z=subprocess.run([sys.executable,'-B',script],cwd=w,env=env,text=True,capture_output=True)
    if z.returncode:
        print(z.stdout[-1100:],z.stderr[-1600:],flush=True);z.check_returncode()
    for f in outputs:compare(w/V/f,ROOT/V/f)
    print('recomputed',script,len(outputs),'files',round(time.monotonic()-a,1),'s',flush=True)
def load_ground(w,local,env):
    import requests
    (w/G/'raw').mkdir(exist_ok=True)
    for row in read(RES/'receipts.csv'):
        f=G/'raw'/(row['fid']+'.gz');dest=w/f
        if local:
            b=gzip.decompress((local/f).read_bytes());os.link(local/f,dest)
        else:
            with requests.Session()as s:
                s.trust_env=False
                a=s.get(row['url'],allow_redirects=False,timeout=(10,75));a.raise_for_status()
                assert not a.is_redirect
                b=a.content
            dest.write_bytes(gzip.compress(b,compresslevel=3,mtime=0))
        assert hashlib.sha256(b).hexdigest()==row['sha256'],row['fid']
    raw='from tt_ground_test import *; from tt_ground_visibility import SECOND, COMMIT; rows=verify(SECOND,COMMIT); blocks=values(rows,read(RES/"receipts.csv")); report(blocks)'
    a=subprocess.run([sys.executable,'-B','-c',raw],env=env,cwd=w,text=True,capture_output=True)
    if a.returncode:print(a.stderr[-900:]);a.check_returncode()
    for f in ['parsing.csv','geometry.csv','scores.csv.gz','cycles.csv','summary.csv','simulations.csv','draws.npz','decision.json']:compare(w/RES/f,ROOT/RES/f)
    print('recomputed 63-file ground test, 4,095 draws per case and timing decision',flush=True)
    execute(w,'tt_ground_selftest.py',[],env)
    execute(w,'tt_ground_after.py',['ground/explore/'+k+'.csv'for k in ['times','combined','models','individual']],env)
def load_tess(w,local):
    import tt_fetch as fetch
    from tt_long import save
    from tt_curves import CODE
    approved={(r['tic'],r['sector']):r for r in fetch.verify(CODE)}
    out=gzrows(V/'all.csv.gz');assert len(approved)==len(out)==1051
    start=Path.cwd()
    try:
        os.chdir(w)
        for i,row in enumerate(out):
            r=approved[row['tic'],row['sector']]
            assert row['archive_sha256']==r['archive_sha256']
            if not int(row['n']):
                assert (r['tic'],r['sector'])==('447061717','37')
                continue
            f=fetch.path(r);f.parent.mkdir(exist_ok=True,parents=True)
            if local and (local/f).is_file():
                for q in [f,f.with_suffix('.json')]:os.link(local/q,q)
            elif local:
                os.chdir(local)
                try:data=fetch.known(r)
                finally:os.chdir(w)
                if data is None:raise FileNotFoundError(f)
                save(r,data,'local original',fetch.utc())
            else:
                data,url=fetch.download(r);save(r,data,url,fetch.utc())
            m,arr=fetch.read_cache(r);assert m['array_sha256']==row['array_sha256'],(i,r['tic'])
    finally:os.chdir(start)
    print('verified 1,050 TESS cadence arrays',flush=True)
def stage(w,cfg):
    for name in cfg['files']:
        f=Path(name);(w/f).parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(ROOT/f,w/f)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',type=Path,help='Original outer directory with ttv/cadence and ttv/ground/raw')
    parser.add_argument('--part',choices=['verify','ground','discovery','all'],default='verify')
    opts=parser.parse_args();local=opts.local.resolve()if opts.local else None
    cfg=audit()
    if opts.part=='verify':return
    with tempfile.TemporaryDirectory(prefix='.tt-replay-',dir=ROOT)as base:
        w=Path(base);env=dict(os.environ,TMPDIR=base,XDG_CACHE_HOME=base,MPLCONFIGDIR=base,CLANG_MODULE_CACHE_PATH=base)
        if opts.part in ('all','ground'):
            stage(w,cfg);load_ground(w,local,env)
        if opts.part in ('all','discovery'):
            w=w/'discovery';w.mkdir();stage(w,cfg);load_tess(w,local)
            # Forecast-writing routines deliberately guard an existing lock. Do
            # not copy the ground locks into the numerical reconstruction stage.
            for f in [G/'lock.json',G/'second.json']:(w/f).unlink()
            steps=[('curves',[]),('fit',['fits.csv','events.csv.gz']),('scan',['timing.csv','alternates.csv']),('empirical',['empirical.csv']),('joint',['joint.csv','joint_term.csv']),('chop',['frequency_bounds.csv','chopping.csv','astrometry_scale.json']),('orbit',['orbit_check.csv']),('deg',['examples.csv','examples_events.csv']),('view',['inclined.csv','inclined_events.csv']),('shapecheck',['limb.csv']),('ground_orbits',['ground/model_list.csv','ground/propagation.csv.gz']),('ground_plan',['ground/predictions.csv.gz','ground/parameters.json']),('trial',['trial.csv']),('activity',['rotation.csv','proxies.csv','correlations.csv'])]
            for k,files in steps:
                for f in files:(w/V/f).unlink(missing_ok=True)
                execute(w,'tt_'+k+'.py',files,env)
    print('PASS',opts.part,flush=True)
if __name__=='__main__':main()
