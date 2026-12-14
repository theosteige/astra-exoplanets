"""Compact and immutable community timing report."""
from ct_fit import *
import shutil
def run():
    inputs=set(Path(x)for x in json.loads((T/'allocation.json').read_bytes())['files'])
    inputs.update(T.glob('*.csv*'));inputs.update((T/'recentered').glob('*.csv*'));inputs.update(Path('.').glob('ct_*.py'))
    inputs.update([Path('tx_replay.py'),T/'m10.json',T/'allocation.json'])
    for p in [Path('CT.md'),T/'replay.log']:
        if p.is_file()and (p.suffix!='.log'or p.read_text().endswith('PASS local\n')):inputs.add(p)
    out=Path('ct_release');out.mkdir(exist_ok=True)
    for z in inputs:
        assert z.resolve().is_relative_to(Path.cwd())
        p=out/z;p.parent.mkdir(exist_ok=True,parents=True)
        if not p.is_file()or sha(p)!=sha(z):shutil.copyfile(z,p)
    data=dict(files={str(p):sha(p)for p in sorted(inputs)},remote='81ded0396a0b25ef469d127f8d0bf88bf64bbe96',science='CT timing experiment, discovery-stage recovery and controls only. No new planet.')
    f=out/'ct_manifest.json';f.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(sha(f),len(inputs)+1,'files',sum(x.stat().st_size for x in inputs),'bytes')
if __name__=='__main__':run()
