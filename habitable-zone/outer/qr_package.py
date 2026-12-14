"""Gather the audit and digest-only archive receipts for independent replay."""
from qr_replay import *
def run():
    base=Q/'allocation.json';files={Path(n)for n in json.loads(base.read_bytes())['files']}
    files.add(base);files.update(Path('.').glob('qr_*.py'))
    files.update(Q/(n+'.csv')for n in OUTPUT);files.update((Q/'discovery').glob('*.json'))
    if Path('QR.md').is_file():files.add(Path('QR.md'))
    for kind in ['replay_public','replay_local']:
        f=Q/(kind+'.log')
        if f.is_file()and f.read_text().endswith('PASS '+kind.split('_')[-1]+'\n'):files.add(f)
    root=Path('qr_release');root.mkdir(exist_ok=True)
    for f in files:
        if not f.resolve().is_relative_to(ROOT):raise ValueError('bad path')
        z=root/f;z.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(f,z)
    obj=dict(files={str(p):dig(p)for p in sorted(files)},time_remote='dd84442d9cee3083d65019d98a27c6d5bad8b547',discovery_remote='c73c109b8f4a35b73a3d32d595566b2580914acf',
            science='Nearby RV pilot, discovery only. No qualified new planet.')
    f=root/'qr_manifest.json';jwrite(f,obj)
    print(len(files)+1,'files',dig(f),sum(x.stat().st_size for x in files),'bytes')
if __name__=='__main__':run()
