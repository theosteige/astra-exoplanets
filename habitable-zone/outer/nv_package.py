"""Gather the audit and digest-only archive receipts for independent replay."""
from nv_replay import *
def run():
    base=D/'allocation.json';files={Path(n)for n in json.loads(base.read_bytes())['files']}
    files.add(base);files.update(Path('.').glob('nv_*.py'))
    files.update(D/(n+'.csv')for n in OUTPUT);files.update((D/'discovery').glob('*.json'))
    if Path('NV.md').is_file():files.add(Path('NV.md'))
    for kind in ['public','local']:
        f=D/(kind+'.log')
        if f.is_file()and f.read_text().endswith('PASS '+kind+'\n'):files.add(f)
    root=Path('nv_release');root.mkdir(exist_ok=True)
    for f in files:
        if not f.resolve().is_relative_to(ROOT):raise ValueError('bad path')
        z=root/f;z.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(f,z)
    obj=dict(files={str(p):dig(p)for p in sorted(files)},time_remote='e846a283c272dc161cbff5ea576738241b795aba',discovery_remote='552738fbd7c5854092e2b54ead036c2a4bb7493c',
            science='Northern RV pilot, discovery only. No qualified new planet.')
    f=root/'nv_manifest.json';jwrite(f,obj)
    print(len(files)+1,'files',dig(f),sum(x.stat().st_size for x in files),'bytes')
if __name__=='__main__':run()
