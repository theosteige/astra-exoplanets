"""Verify and reproduce the CHEOPS branch in a self-removing staging directory.
Use --discovery for the ten diagnostic hosts, --all for all 99, --rv to repeat the signed tests.
Omit --local to request fresh public products. No reserved CHEOPS or TESS visit is required or authorized.
"""
import argparse,sys,os,tempfile,math,shutil,hashlib,json,gzip,csv
from pathlib import Path
from types import SimpleNamespace
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
BASE='6f4131026f176dc30b8304bb2de2d3b6522403b23856cef1cc371c3ec03305b4'
FREEZE='eda5a09b41a23b64635b5ead1be77506506399eec03c2a06f5634452f7704d48'
HERE=Path(__file__).resolve().parent
KEYS={439403362,251848941,68581262,218263393,119147875,122613513,201186294,390651552,178351350,406941612}
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def load(f):return json.loads(Path(f).read_bytes())
def zipped(f):return json.loads(gzip.decompress(Path(f).read_bytes()))
def verify():
    files=set()
    for f,h in [('cheops/allocation.json',BASE),('cheops/rv/freeze.json',FREEZE)]:
        if sha(HERE/f)!=h:raise ValueError(f)
        files.add(f)
        for n,r in load(HERE/f)['files'].items():
            if sha(HERE/n)!=r:raise ValueError(n)
            files.add(n)
    print('verified CHEOPS and RV manifest dependencies',len(files),flush=True)
    return files
def compare(a,b,k=''):
    if isinstance(a,dict):
        if set(a)!=set(b):raise ValueError((k,set(a)^set(b)))
        for x,y in a.items():compare(y,b[x],k+'/'+x)
    elif isinstance(a,(list,tuple)):
        if len(a)!=len(b):raise ValueError((k,len(a),len(b)))
        for j,(v,w) in enumerate(zip(a,b)):compare(v,w,k+'/'+str(j))
    elif isinstance(a,str)and a.startswith('[{'):compare(json.loads(a),json.loads(b),k)
    elif isinstance(a,(int,float)):
        if a==b or math.isnan(a)and math.isnan(b):return
        if not math.isfinite(a+b):raise ValueError((k,a,b))
        tol=2.e-6 if abs(a)>1.e4 else max(2.e-7,abs(a)*2.e-6)
        if abs(a-b)>tol:raise ValueError((k,a,b))
    elif a!=b:raise ValueError((k,a,b))
def cp(src,dst):
    if not src.is_file():raise FileNotFoundError(src)
    dst.parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(src,dst)
def stage_raw(src,dst):
    # Raw products are read-only throughout this replay. Avoid temporary copies
    # of local products in this same working tree when disk space is scarce.
    dst.parent.mkdir(exist_ok=True,parents=True)
    if src.resolve().is_relative_to(HERE):
        try:os.link(src,dst);return
        except OSError:pass
    cp(src,dst)
def products(ids,local):
    from ch_fetch import roster,C,RAW,paths,check_space,visit,tess,tess_base,read
    from ch_series import tess_path
    st,vs,pr,ts=roster();check_space()
    items=[x for x in zipped(C/'products.json.gz')if x['tic']in ids]
    groups=defaultdict(list);tasks=[]
    for a in items:
        t=a['tic'];s=a['key'];kind=a['kind']
        if kind in ('default','rinf'):
            groups[t,kind].append(s)
        else:tasks.append(('tess',a))
    for (t,ap),keys in sorted(groups.items()):tasks.extend((ap,keys[j:j+14])for j in range(0,len(keys),14))
    def task(job):
        typ,a=job;check_space()
        if typ in ('default','rinf'):
            if local:
                for key in a:
                    for f in paths(key,typ):stage_raw(local/f,f)
            else:
                status=visit(a,typ)
                if status['failed']:raise ValueError(('CHEOPS failed',a))
            return len(a)
        t=a['tic'];s=a['key'];kind=a['kind'];r=ts[t,s];h=st[t]
        if local:
            dest=tess_base(t,s,False)
            for d in ['observations','supplemental','tglc_data','deeper/native','late/native','cheops/raw/tess','cheops/raw/tglc','cheops/raw/cut','cheops/raw/spoc']:
                p=local/d/str(t)/dest.name
                if p.is_file()and sha(p)==a['extract']:
                    stage_raw(p,dest);stage_raw(p.with_suffix('.json'),dest.with_suffix('.json'));break
            else:raise ValueError((t,s,'missing local product'))
        elif kind=='tglc':
            import tglc
            tglc.ROOT=RAW/'tglc'
            gaia=next(r['gaia']for r in read(C/'aliases.csv')if int(r['tic'])==t)
            tglc.getone(dict(tic=t,sector=s,gaia=gaia,cam=r['camera'],ccd=r['ccd'],ra=h['ra'],dec=h['dec']))
        elif kind=='cutout':
            from ch_cut import cut
            cut(t,s)
        elif kind in ('2min','qlp'):tess(t,s)
        else:raise ValueError(kind)
        return 1
    with ThreadPoolExecutor(min(2,max(1,int(os.environ.get("CH_WORKERS",2)))))as pool:
        count=sum(pool.map(task,tasks))
    delta=[]
    for a in items:
        kind=a['kind'];k=a['key'];t=a['tic']
        f,m=paths(k,kind)if kind in ('default','rinf')else(tess_path(t,k),tess_path(t,k).with_suffix('.json'))
        if sha(f)!=a['extract']:raise ValueError(('numeric extraction changed',t,k,kind))
        if load(m)['sha256']!=a['sha256']:
            if kind!='cutout':raise ValueError(('archive changed',t,k,kind))
            delta.append((t,k,'new archive wrapper identical numeric extraction'))
    print('verified products',count,'regenerated TESSCut wrappers',delta,flush=True)
def discovery(local,full):
    from ch_fetch import C,roster,put
    from ch_scan import analyze
    from ch_clocks import process,encode,signed_peaks
    from ch_modes import fit,TARGETS,M
    st,vs,p,ts=roster()
    ids=set(st)if full else KEYS
    products(ids,local)
    scans=zipped(C/'scans.json.gz')
    ref={};count=0
    for expected in scans:
        if expected['tic']not in ids:continue
        q=analyze(expected['key'],expected['aperture'])
        compare(expected,q,expected['key']);count+=1
    print('matched signed single-visit fits',count,flush=True)
    from ch_inventory import write
    # Rebuild peak summaries from already numerically cross-checked receipts.
    for ap in ['default','rinf']:
        write('peaks_'+ap+'.csv',[r for x in scans if x['aperture']==ap for r in x['peaks']])
    cand=defaultdict(list)
    for r in signed_peaks():
        if r['keep']:cand[r['tic']].append(r)
    for mode in ['dense','guided']:
        n=0;trials=0
        for z in zipped(C/(mode+'.json.gz')):
            t=z['tic']
            if t not in ids:continue
            result=process(t,mode,cand[t]);compare(z,result,mode+str(t))
            put(C/mode/f'{t}.json',encode(result));n+=1;trials+=result['n']
            if n%20==0:print(mode,n,flush=True)
        print('matched',mode,n,'stars',trials,'trials',flush=True)
    for t in TARGETS:
        for mode,power in [('main',17),('wide',15),('sap',15)]:
            stats,draws=fit(t,mode,power)
            compare(load(M/f'{t}_{mode}.json'),stats,str(t)+mode)
            if mode=='main':
                import numpy as np
                saved=np.loadtxt(M/f'{t}_samples.csv',skiprows=1,delimiter=',')
                np.testing.assert_allclose(draws,saved,atol=1.e-7,rtol=1.e-10)
                epochs=np.loadtxt(M/f'{t}_epochs.csv',skiprows=1,delimiter=',')
                for row in epochs:
                    q=np.percentile(draws[:,0]+row[0]*draws[:,1],[2.5,16,50,84,97.5])
                    np.testing.assert_allclose(row[1:],q,atol=1.e-7,rtol=1.e-11)
    print('matched both local transit modes, 8192 draws, all epochs and four stress fits',flush=True)
    if full:
        import ch_pairs,ch_stress,ch_ttv,ch_wings
        for m in [ch_pairs,ch_stress,ch_ttv,ch_wings]:
            old=m.write
            try:
                m.write=verify_csv
                m.run()
            finally:m.write=old
def verify_csv(name,rows):
    # Compare recalculated summaries in memory. Never overwrite locked metadata.
    expect=list(csv.DictReader((HERE/'cheops'/name).open()))
    if len(expect)!=len(rows):raise ValueError((name,len(expect),len(rows)))
    for ix,(u,v)in enumerate(zip(expect,rows)):
        if u.keys()!=v.keys():raise ValueError((name,ix,'columns'))
        for k,y in v.items():
            x=u[k]
            if x==str(y) or (x==''and y is None):continue
            label=f'{name}/{ix}/{k}'
            if x.startswith('['):compare(json.loads(x),json.loads(str(y)),label)
            else:compare(float(x),float(y),label)
    print('matched',name,len(rows),flush=True)
def rv(local):
    from ch_rvread import go
    from ch_rvcore import analyze
    from ch_rvguard import R
    p=HERE/R/'out/results.json'
    expected=load(p)
    if local:
        for n in ['rows.csv','vizier.csv','new_harps.csv']:
            src=local/R/'out'/n
            if src.is_file():cp(src,R/'out'/n)
        src=local/R/'out/rows.csv'
        data=list(csv.DictReader(src.open()));groups=defaultdict(list)
        for v in data:
            v['tic']=int(v['tic']);groups[v['source']].append(v)
        sets={'ESPRESSO_VIZIER':groups['ESPRESSO_VIZIER'],'ESPRESSO_CCF':groups['ESO_ESPRESSO'],'HARPS_NEW':groups['ESO_HARPS'],'GJ160_BULK':groups['HARPS_br']+groups['CLS_br'],'CLS_br':groups['CLS_br'],'HARPS_br':groups['HARPS_br']}
        if sets['ESPRESSO_VIZIER']and sets['HARPS_NEW']:sets['ESPRESSO_PLUS_NEW_HARPS']=sets['ESPRESSO_VIZIER']+sets['HARPS_NEW']
        fits={k:analyze(v[0]['tic'],v,k) for k,v in sets.items()if v}
    else:
        from ch_rvpublic import public
        fits=public(FREEZE,list(csv.DictReader((HERE/R/'out/rows.csv').open())))
    compare(expected['results'],fits,'rv');print('matched RV fits',len(fits),flush=True)
    # Two acquisition adapters for registered observations. Keep the original errors.
    from ch_rvcore import T
    from ch_rvdiagnostics import generate
    from ch_rvread import read
    v=list(read(R/'out/vizier.csv'));h=list(read(R/'out/new_harps.csv'))
    compare(load(HERE/R/'out/vizier.json')['result'],analyze(T,v,'ESPRESSO_VIZIER'),'vizier')
    compare(load(HERE/R/'out/new_harps.json')['joint'],analyze(T,v+h,'ESPRESSO_PLUS_NEW_HARPS'),'additional HARPS')
    compare(load(HERE/R/'out/posthoc.json'),generate(),'posthoc diagnostic')
    print('matched the signed ESPRESSO test and separately labelled diagnostic checks',flush=True)
def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('--local',type=Path);arg.add_argument('--discovery',action='store_true')
    arg.add_argument('--all',action='store_true');arg.add_argument('--rv',action='store_true');q=arg.parse_args()
    local=q.local.resolve()if q.local else None
    deps=verify()
    if not(q.rv or q.discovery or q.all):return
    with tempfile.TemporaryDirectory(prefix='.ch-check-',dir=HERE)as d:
        root=Path(d)
        for n in deps|{'common.py','ch_vizfix.py','ch_harps.py','ch_rvdiagnostics.py','ch_rvpublic.py'}:cp(HERE/n,root/n)
        os.environ.update(P='previous',TMPDIR=str(root),XDG_CACHE_HOME=str(root),MPLCONFIGDIR=str(root),PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
        sys.path.insert(0,str(root));os.chdir(root)
        try:
            if local:
                # This read-only replay stages existing numerical extracts. It
                # does not need a second archive download. Keep the approved
                # 13 GiB local reserve. Public retrieval retains its 15 GiB floor.
                import ch_fetch
                def local_space():
                    if shutil.disk_usage(root).free < 13*2**30:raise RuntimeError('local free-space floor')
                ch_fetch.check_space=local_space
                print('local staging reserve 13 GiB',flush=True)
            if q.discovery or q.all:discovery(local,q.all)
            if q.rv:rv(local)
        finally:os.chdir(HERE)
if __name__=='__main__':main()
