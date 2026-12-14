from kp_times import *
def run():
    p=P/'time_lock.json'
    if p.exists()or(P/'dates').exists():raise FileExistsError
    deps={Path(k)for k in ['KP_TIME.md','nv_base.py','nv_viz.py','nv_guard.py','nv_roster.py','nv_disjoint.py','qr_viz.py','qr_nasa.py','qr_prior.py','quiet/defaults.csv.gz','north/hosts.csv.gz','north/tables.csv','north/exclusions.json','pfs/hosts.csv','quiet/tables.csv']}
    deps.update(Path('.').glob('kp_*.py'))
    deps.update(k for k in P.iterdir()if k.is_file()and k.suffix in ('.json','.csv','.gz'))
    lock=dict(utc=now(),role='3,463 KOA KPF metadata tuples on seven labels. Product lists only. No calibration or science observations.',files={str(f):dig(f)for f in sorted(deps)})
    jwrite(p,lock);code=dig(p);rows=authorized(code)
    print(code,len(deps),sum(f.stat().st_size for f in deps),len(rows))
if __name__=='__main__':run()
