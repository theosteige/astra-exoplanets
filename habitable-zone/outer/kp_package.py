from kp_replay import *
def package():
    lock=P/'calibration_3_lock.json'
    paths={Path(k)for k in raw(lock)['files']}
    paths.add(lock);paths.update(Path('.').glob('kp_*.py'))
    paths.update(Path(k)for k in 'nv_meta.py tt_reports.py tt_public.py tt_rank.py tt_roster.py pfs/hosts.csv'.split())
    paths.update(p for p in P.rglob('*')if p.is_file()and p.suffix in ('.csv','.json','.gz','.jsonl'))
    if Path('KP.md').is_file():paths.add(Path('KP.md'))
    if (P/'replay.log').exists()and (P/'replay.log').read_text().endswith('PASS local replay, six derived tables. No science measurements.\n'):paths.add(P/'replay.log')
    root=ROOT/'kp_release'
    for p in sorted(paths):
        if not p.resolve().is_relative_to(ROOT):raise ValueError(p)
        d=root/p;d.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,d)
    m=root/'kp_manifest.json'
    jwrite(m,dict(files={str(p):dig(p)for p in sorted(paths)},purpose='Public KPF metadata feasibility and calibration schema only. No science measurements.'))
    print(m.name,dig(m),len(paths),sum(p.stat().st_size for p in paths))
if __name__=='__main__':package()
