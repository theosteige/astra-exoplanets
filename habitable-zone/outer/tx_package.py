"""Compact TX2 release. Existing TT dependencies retain their original bytes."""
from tx_rank import *
import shutil
def run():
    files=set()
    for f in [X/'lock.json',V/'lock.json']:
        r=json.loads(f.read_bytes());files.add(f);files.update(Path(k)for k in r['files'])
    files.update(p for p in X.iterdir()if p.suffix in ['.json','.gz','.csv'])
    files.update(Path('co').glob('*.csv'))
    files.update(Path(z)for z in ['tt_chop.py','tt_joint.py','tt_view.py','tt_deg.py','tt_orbit.py','tt_orbit.cpp','tx_6898_profile.py','tx_6898_meta.py','tx_pair.cpp','tx_pair.py','tx_pair_refine.py','tx_pair3d.py','tx_replay.py','tx_package.py','co_sweep.cpp','co_series.py','co_sweep.py','co_check.py','co_phase.py'])
    files.update(V/z for z in ['fits.csv','all.csv.gz','examples.csv','joint.csv'])
    for p in [Path('TX.md'),X/'replay.log']:
        if p.is_file()and (p.suffix!='.log'or p.read_text().endswith('PASS all\n')):files.add(p)
    root=Path('tx_release');root.mkdir(exist_ok=True)
    for p in files:
        assert p.resolve().is_relative_to(Path.cwd())
        q=root/p;q.parent.mkdir(parents=True,exist_ok=True)
        if not q.exists()or sha(q)!=sha(p):shutil.copyfile(p,q)
    metadata=dict(files={str(p):sha(p)for p in sorted(files)},remote='c783e69b553e452b49679f4f5e4eaa1f68ca8fca',science='Exploratory timing survey and phase-modulated transit search on existing 2-min discoveries only. No validated new planet.')
    f=root/'tx_manifest.json';f.write_text(json.dumps(metadata,sort_keys=True,indent=2)+'\n')
    print('manifest',sha(f),len(files)+1,'files',sum(p.stat().st_size for p in files))
if __name__=='__main__':run()
