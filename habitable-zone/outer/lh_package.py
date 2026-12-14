"""Assemble discovery-only LHS release with exact input provenance."""
from lh_replay import *
def run():
    files={Path(x)for x in json.loads((P/'lock.json').read_bytes())['files']}
    files.update({P/'lock.json',Path('lh_orbits.cpp')})
    files.update(Path('.').glob('lh_*.py'))
    files.update(P/x for x in OUTPUT)
    if Path('LH.md').is_file():files.add(Path('LH.md'))
    for name in ('local','public'):
        f=P/(name+'.log')
        if f.is_file() and f.read_text().endswith('PASS '+name+'\n'):files.add(f)
    out=Path('lh_release');out.mkdir(exist_ok=True)
    for n in files:
        assert n.resolve().is_relative_to(ROOT)
        f=out/n;f.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(n,f)
    data=dict(files={str(f):sha(f)for f in sorted(files)},signed='bc234960f80bb36200012af7225ab1b637365e13',science='Exploratory LHS 1903 timing variations only. No detected additional planet.')
    dest=out/'lh_manifest.json';dest.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
    print(len(files)+1,sha(dest),sum(n.stat().st_size for n in files))
if __name__=='__main__':run()
