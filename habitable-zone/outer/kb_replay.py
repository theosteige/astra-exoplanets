"""Verify the compact K2 host study. Rebuild in an isolated directory beneath this script."""
import argparse,shutil,subprocess,tempfile,sys,os,math,io,gzip,re,json,csv,hashlib
from pathlib import Path
HERE=Path(__file__).resolve().parent
PREC='00816ecc0649e4e1d3192b42f737bd04b503b6b9a47e477e66dbd973bfbd276c'
BASE='725c9cad353c6600711936525ff8e2c85584dbb2f1f41ff458b5886587a3d1df'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with Path(p).open()as f:return list(csv.DictReader(f))
def load(p):return json.loads(Path(p).read_bytes())
def verify():
    names=set()
    for p,code in [('kbridge/roster.json',BASE),('kbridge/prospective/freeze.json',PREC)]:
        if sha(HERE/p)!=code:raise ValueError(p+' lock mismatch')
        names.add(p)
        for n,h in load(HERE/p)['files'].items():
            if sha(HERE/n)!=h:raise ValueError('changed file '+n)
            names.add(n)
    return names
def compare(a,b,label=''):
    if isinstance(a,dict):
        assert a.keys()==b.keys(),label
        for k,v in a.items():compare(v,b[k],label+'/'+k)
    elif isinstance(a,(list,tuple)):
        assert len(a)==len(b),(label,len(a),len(b))
        for i,(x,y)in enumerate(zip(a,b)):compare(x,y,label+'/'+str(i))
    elif isinstance(a,str)and a.startswith('[{'):
        compare(json.loads(a),json.loads(b),label)
    elif isinstance(a,(int,float)):
        assert math.isclose(a,b,rel_tol=2.e-6,abs_tol=1.e-5),(label,a,b)
    else:assert a==b,(label,a,b)
def product(row,local):
    from kb_fetch import RAW,roster,k2,k2_paths,check_space
    from acquire import get_one
    from types import SimpleNamespace
    e=int(row['epic']);t=int(row['tic']);s=int(row['visit']);kind=row['method']
    check_space()
    if row['mission']=='K2':
        m,p=k2_paths(e,s,kind)
        if local:
            p.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(local/p,p);shutil.copyfile(local/m,m)
        k2(e,s,kind)
        meta=load(m)
        assert meta['sha256']==row['sha256']
        if local:assert sha(p)==row['extracted']
        return
    r=roster()[2][t,s];assert e==int(r['epic'])
    p=RAW/'tess'/str(t)/f'{s:03d}.npz';m=p.with_suffix('.json')
    p.parent.mkdir(exist_ok=True,parents=True)
    if not int(row['used']):
        p.with_suffix('.absent').write_text(json.dumps(dict(code=404,url=row['url'])));return
    if local:
        for d in ['observations','supplemental','tglc_data','deeper/native','late/native','kbridge/raw/tess','kbridge/raw/spoc','kbridge/raw/tglc']:
            src=local/d/str(t)/p.name
            if not src.is_file()or sha(src)!=row['extracted']:continue
            shutil.copyfile(src,p);shutil.copyfile(src.with_suffix('.json'),m);break
        if not p.exists():raise FileNotFoundError(row['url'])
    elif kind=='tglc':
        import tglc
        tglc.ROOT=RAW/'tess'
        gaia=int(re.search(r'gaiaid-([0-9]+)-s',row['url'])[1]);h=roster()[0][e]
        status=tglc.getone(dict(tic=t,sector=s,cam=r['camera'],ccd=r['ccd'],gaia=gaia,ra=h['ra'],dec=h['dec']))
        if status!='ok':raise RuntimeError(row['url']+' '+status)
    else:
        x=SimpleNamespace(**r);x.discovery=True
        if kind!=r['method']:raise ValueError(row['url'])
        if get_one(x,RAW/'tess')!='ok':raise RuntimeError(row['url'])
    meta=load(m)
    if meta['sha256']!=row['sha256'] or sha(p)!=row['extracted']:raise ValueError(row['url']+' checksum')
def discovery(local,all_stars):
    from kb_fetch import roster,K
    from kb_scan import fit
    from kb_anchor import inspect
    from kb_guided import allowed,evaluate
    from kb_controls import evaluate as control,selected
    from concurrent.futures import ThreadPoolExecutor
    roster()
    rows=[json.loads(l)for l in gzip.open(K/'series.jsonl.gz','rb')]
    t={int(r['epic']) for r in read(K/'prospective/clocks.csv')}
    t|={212048748,248545986,249622103,212460519}
    t|={int(r['epic'])for r in read(K/'controls.csv')}
    if all_stars:t={r['epic']for r in rows}
    tasks=[r for r in read(K/'inputs.csv')if int(r['epic'])in t]
    with ThreadPoolExecutor(2)as pool:
        for j,_ in enumerate(pool.map(lambda v:product(v,local),tasks),1):
            if j%80==0 or j==len(tasks):print('Archive rows checked',j,len(tasks),flush=True)
    for j,a in enumerate(rows):
        e=a['epic']
        if e not in t:continue
        g=fit(e);g['peaks']=len(g['peaks'])
        x=a['discovery'];x.pop('utc')
        compare(x,g,str(e)+'/discovery')
        anchors=inspect(e);compare(a['anchors']['rows'],anchors,str(e)+'/anchors')
        easy=[q for q in anchors if allowed(q)]
        if easy:compare(a['guided'],evaluate(e,easy),str(e)+'/guided')
        else:assert not a['guided']['screen']
        print('Reproduced',e,g['peaks'],len(anchors),flush=True)
    ref=read(K/'controls.csv');ct=0
    for e,h,x,o in selected():
        model=control(e,h,x,o);row=ref[ct]
        for k,v in model.items():compare(row[k] if k=='name'else float(row[k]),v,k)
        ct+=1
    assert ct==len(ref)
    print('Discovery hosts and controls reproduced',len(t),ct,flush=True)
def test(local):
    import kb_test
    result=load(HERE/'kbridge/tests/results.json')
    if result['forecast']!=PREC:raise ValueError('unrecognized result')
    if local:
        for v in result['used'].values():
            e,c,m=v['epic'],v['campaign'],v['kind']
            path=Path('kbridge/tests/raw')/m
            path.mkdir(parents=True,exist_ok=True)
            for suffix in ['json','txt.gz'if m=='sff'else'npz']:
                p=path/f'{e}_c{c}.{suffix}';shutil.copyfile(local/p,p)
    out,ctrl,used=kb_test.run(PREC,not bool(local))
    compare(result['outcomes'],out,'test')
    for key,m in used.items():
        assert m['sha256']==result['used'][key]['sha256']
    src=read(HERE/'kbridge/tests/shifts.csv')
    assert len(src)==len(ctrl)
    for a,b in zip(src,ctrl):
        for k in a:compare(float(a[k]),b[k],k)
    print('C18 fixed tests reproduced',len(out),len(used),len(ctrl),flush=True)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--tests',action='store_true');parser.add_argument('--discovery',action='store_true')
    parser.add_argument('--all-stars',action='store_true');parser.add_argument('--local-root',type=Path)
    x=parser.parse_args();local=x.local_root.resolve()if x.local_root else None
    files=verify();print('Verified allocation and prospective manifests',len(files),flush=True)
    if not(x.tests or x.discovery or x.all_stars):return
    with tempfile.TemporaryDirectory(dir=HERE,prefix='host-verification-')as f:
        root=Path(f)
        for name in sorted(files|{'common.py'}):
            d=root/name;d.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(HERE/name,d)
        os.environ.update(P='previous',TMPDIR=str(root),XDG_CACHE_HOME=str(root),MPLCONFIGDIR=str(root))
        sys.path.insert(0,str(root));os.chdir(root)
        try:
            if x.discovery or x.all_stars:discovery(local,x.all_stars)
            if x.tests:test(local)
        finally:os.chdir(HERE)
if __name__=='__main__':main()
