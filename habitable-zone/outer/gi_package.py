"""Portable GI package with content checksums and static catalog snapshots."""
from gi_fit import *
import shutil
def run():
    files=set(Path(z)for z in json.loads((G/'allocation.json').read_bytes())['files'])
    files.update([G/'allocation.json',G/'initial_reader.log',G/'fetch.log',G/'retry.log'])
    files.update(Path('.').glob('gi_*.py'));files.update(G.glob('*.csv*'));files.update((G/'wide').glob('*.csv*'))
    files.update(Path(z)for z in ['tx_pair.py','tx_pair.cpp','tx_replay.py'])
    for p in [Path('GI.md'),G/'replay.log']:
        if p.is_file()and(p.suffix!='.log'or p.read_text().endswith('PASS local\n')):files.add(p)
    out=Path('gi_release');out.mkdir(exist_ok=True)
    for p in files:
        assert p.resolve().is_relative_to(Path.cwd())
        dest=out/p;dest.parent.mkdir(parents=True,exist_ok=True)
        if not dest.exists()or sha(p)!=sha(dest):shutil.copyfile(p,dest)
    obj=dict(files={str(p):sha(p)for p in sorted(files)},remote='9b9ca9f4c4a943f79f505b2b782faa9741283483',science='GI survey of existing transit ephemerides. Discovery only. No new planet identified.')
    m=out/'gi_manifest.json';m.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
    print(sha(m),len(files)+1,'files',sum(p.stat().st_size for p in files),'bytes')
if __name__=='__main__':run()
