"""Collect signed inputs and proposals plus discovery receipts; no test measurements."""
from nd_bound import *
from nd_adjust import AMENDED,AD,verify_adapter,correction,location,DATA,WIN
ADCODE='34be64ee54b499ffce25055a31a27037df1b7c098df037ff3ef40f0fe2f076b1'
import shutil
BUNDLE=Path('nd_release')
TOP='1a213be305e73a3160050d99c3216a169b47afc1d1de7b2b643b53cdb1c5b973'
def package(second):
    q=auth(TOP,second)
    if second!=DATA or TOP!=WIN:raise ValueError('version')
    verify_adapter(ADCODE)
    inputs={AMENDED,WINDOW,RELEASE,Path('ND_RESULTS.md'),Path('nd_package.py'),Path('nd_replay.py')}
    for src in (WINDOW,RELEASE,AMENDED):
        for k,h in json.loads(src.read_bytes())['files'].items():
            f=Path(k)
            if dig(f)!=h:raise ValueError('dependency '+str(f))
            inputs.add(f)
    if sum(map(len,raw(DRAFT,second).values()))!=826:raise ValueError('count')
    inputs.update(f for directory in [OBS,OUT,AD]for f in directory.iterdir()if f.is_file()and f.suffix in ('.csv','.gz','.json'))
    if any(len(read(root/(v+'.csv')))!=2 for root in (OUT,AD)for v in ['screen','window_screen']):raise ValueError('screens')
    for f in sorted(inputs):
        dst=BUNDLE/f
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or not dst.resolve().is_relative_to(BUNDLE.resolve()):raise ValueError('path')
        b=gzip.decompress(f.read_bytes())if f.suffix=='.gz'else f.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('personal path '+str(f))
        dst.parent.mkdir(parents=True,exist_ok=True)
        if dst.exists()and dig(dst)!=dig(f):raise ValueError('existing '+str(dst))
        if not dst.exists():shutil.copyfile(f,dst)
    h={str(f):dig(BUNDLE/f)for f in sorted(inputs)}
    root=BUNDLE/'nd_manifest.json'
    jwrite(root,dict(files=h,timing=CODE,discovery=second,allocation=DRAFT,window=TOP,adapter=ADCODE,scope='Two NEID discovery screens, preserved primary failure and subsequent diagnostic, calendar-based reserve sensitivity, three named control systems. No reserved test velocity.'))
    print('PASS',len(h),sum(f.stat().st_size for f in inputs),dig(root))
if __name__=='__main__':package(sys.argv[1])
