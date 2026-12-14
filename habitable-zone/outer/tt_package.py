"""Make a compact, read-only numerical release without raw photometry."""
from tt_ground_visibility import *
def run():
    verify(SECOND,COMMIT)
    root=Path('tt_release');root.mkdir(exist_ok=True)
    files=set()
    for p in [V/'lock.json',G/'lock.json',G/'second.json',RES/'completed.json']:
        files.add(p);files.update(Path(k)for k in json.loads(p.read_bytes())['files'])
    files.update(Path('tt_'+x+'.py')for x in ['ground_visibility','ground_public','ground_after','trial','activity','replay','footprint','detector','package'])
    files.update(V/x for x in ['replay.log','ground/public_only.json','ground/visibility.csv','rotation.csv','proxies.csv','correlations.csv','trial.csv','footprints.json','detector.csv','astrometry_scale.json'])
    files.update((G/'explore').glob('*.csv'))
    if Path('TT.md').exists():files.add(Path('TT.md'))
    for p in files:
        assert p.resolve().is_relative_to(Path.cwd())and '..'not in p.parts
        q=root/p;q.parent.mkdir(parents=True,exist_ok=True)
        if not q.exists()or sha(q)!=sha(p):shutil.copyfile(p,q)
    cfg=dict(phase='Disjoint TESS discovery followed by two-stage public-only ground timing trial',forecast=FORECAST,second=SECOND,remote=COMMIT,files={str(p):sha(p)for p in sorted(files)})
    f=root/'tt_manifest.json';f.write_text(json.dumps(cfg,indent=2,sort_keys=True)+'\n')
    print('package',len(files)+1,sha(f),sum(p.stat().st_size for p in files))
if __name__=='__main__':run()
