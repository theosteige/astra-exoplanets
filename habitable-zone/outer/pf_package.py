from pf_replay import *
def package():
    lock=F/'time_lock.json';paths={Path(k)for k in json.loads(lock.read_bytes())['files']}
    paths.add(lock);paths.update(Path('.').glob('pf_*.py'));paths.update([Path('tt_public.py'),Path('tt_reports.py')])
    paths.update(p for p in F.rglob('*')if p.is_file()and p.suffix in ('.csv','.json','.gz','.jsonl'))
    if Path('PF.md').is_file():paths.add(Path('PF.md'))
    if (F/'replay.log').exists()and (F/'replay.log').read_text().endswith('PASS replay, all eight derived tables\n'):paths.add(F/'replay.log')
    root=Path('pf_release')
    for p in sorted(paths):
        if not p.resolve().is_relative_to(ROOT):raise ValueError(p)
        d=root/p;d.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,d)
    m=root/'pf_manifest.json';jwrite(m,dict(files={str(p):dig(p)for p in sorted(paths)},time_remote='21de1df79fd0a64cc10260b4992f842fc5e3e61b',decision='Preserve all velocity records. No measurements retrieved.'))
    print(len(paths)+1,dig(m),sum(p.stat().st_size for p in paths))
if __name__=='__main__':package()
