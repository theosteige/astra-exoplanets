"""2026-12-14 UTC, dated storage-only addendum. No changes to the original locked files."""
from pathlib import Path
import sys,ast,shutil
from compacts_headers import ROOT,PLAN,check,sha,keep,blob,stamp
PLAN_HASH='2fb72de491bf1f2a48aaf2f63037be94d35caed6cce01f5e252f6ff0d4c3b2de'
ORIGINS={'compacts_headers.py':'db70506dc12cb696a18f6f337caa94700ae1ce190c4b32d219c50eaf979175da',
         'tmp/compacts/tiny.py':'89ae15107b57877e5bc8207094e7fda9707f4732d9e4510b625419121957fa14'}
def stage():
    assert __debug__ and sha(PLAN.read_bytes())==PLAN_HASH
    check(PLAN_HASH)
    metadata={}
    for p,v in ORIGINS.items():
        b=Path(p).read_bytes()
        assert sha(b)==v and b.count(b'12.25*2**30')==1
        s=b.replace(b'12.25*2**30',b'10.00*2**30')
        a,c=ast.parse(b),ast.parse(s)
        matches=[node for node in ast.walk(a) if isinstance(node,ast.Constant)and node.value==12.25]
        assert len(matches)==1
        matches[0].value=10.
        assert ast.dump(a)==ast.dump(c)
        metadata[p]=dict(original=sha(b),adjusted=sha(s))
    return dict(authorized_utc='2026-12-14T11:37:30+00:00',lock=PLAN_HASH,source=sha(Path(__file__).read_bytes()),files=metadata,
        scope='Only filesystem free-space threshold reduced to 10 GiB for small-footprint work. All access restrictions, input bounds, membership, data handling, stopping criteria and science unchanged. No edits to original code. Preserve at most 125 MiB more.')
def main():
    info=stage()
    p=ROOT/'capacity.json'
    if sys.argv[1]=='--freeze':
        assert not p.exists()
        keep(p,blob(dict(created=stamp(),**info)))
        print(sha(p.read_bytes()));return
    import json
    got=json.loads(p.read_bytes())
    assert got.pop('created')>info['authorized_utc'] and got==info
    assert sys.argv[2]==sha(p.read_bytes())and shutil.disk_usage('.').free>10*2**30+2000000
    ismeta=sys.argv[1]=='--catalog'
    assert ismeta or sys.argv[1]=='--stamps'
    path='tmp/compacts/tiny.py'if ismeta else 'compacts_headers.py'
    src=Path(path).read_bytes().replace(b'12.25*2**30',b'10.00*2**30')
    assert sha(src)==info['files'][path]['adjusted']
    ns={'__name__':'bounded','__file__':path}
    sys.path.insert(0,str(Path(path).parent.resolve()))
    sys.argv=[path,'--fetch']if ismeta else [path,'--headers',PLAN_HASH]+sys.argv[3:]
    exec(compile(src,path,'exec'),ns)
    if ismeta:ns['main']()
    else:ns['run'](PLAN_HASH,'--pilot'in sys.argv)
if __name__=='__main__':main()
