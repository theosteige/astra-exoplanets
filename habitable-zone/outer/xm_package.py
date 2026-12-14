"""Archive approved public D data, identity-only registers, code, predictions and diagnostics."""
from xm_release import *
import shutil
BUNDLE=Path('mx_release')
DISC='4ea72c78b4d80c50d0adea950ecf909219c09198aa77b232c93cb9b9973a69ff'
def package():
    if dig(LOCK)!=DISC:raise ValueError('release')
    second=XM/'confirm.json';h=dig(second);obs=opened(DISC,h)
    if {k:len(v)for k,v in obs.items()}!={'dr1':295,'g12o':179,'l3154':45,'l3154i':45}:raise ValueError('size')
    paths={LOCK,second,Path('XM_RESULTS.md')}
    for meta in [second,LOCK]:
        for name,val in json.loads(meta.read_text())['files'].items():
            f=Path(name)
            if dig(f)!=val:raise ValueError('hash '+name)
            paths.add(f)
    paths.update(f for f in Path('.').glob('xm_*.py'))
    for group in [SRC,XM/'analysis',XM/'diagnostics']:
        paths.update(p for p in group.glob('*')if p.is_file()and p.suffix in ('.csv','.json'))
    for p in paths:
        dest=BUNDLE/p
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or not dest.resolve().is_relative_to(BUNDLE.resolve()):raise ValueError('path')
        b=gzip.decompress(p.read_bytes())if p.suffix=='.gz'else p.read_bytes()
        if b'/Us'+b'ers/'in b:raise ValueError('absolute path '+str(p))
        dest.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,dest)
    data={str(p):dig(BUNDLE/p)for p in sorted(paths)}
    out=BUNDLE/'xm_manifest.json'
    jwrite(out,dict(timing=AUTH,allocation=DISC,discovery=h,files=data,scope='Discovery and controls only for four RV systems. No new held-out measurements.'))
    print('manifest',dig(out),len(paths),sum(f.stat().st_size for f in paths))
if __name__=='__main__':package()
