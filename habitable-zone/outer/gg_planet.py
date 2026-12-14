"""Prior published planetary ephemerides only. Never reads observational data."""
from nv_base import *
from jr_guard import hz
U=Path('harpn649')
def gather():
    f=U/'prior.csv';src=H/'ref/nasa_ps.dat'
    if f.exists()or (U/'allocation.json').exists():raise ValueError('sealed')
    terms='hostname tic_id pl_name pl_orbper pl_orbpererr1 pl_orbtper pl_tranmid pl_orbeccen pl_orblper pl_rvamp pl_bmasse pl_orbper_reflink st_mass st_rad st_teff st_rotp'.split()
    if dig(src)!=json.loads((U/'corpus.json').read_bytes())['checks']['nasa_ps.dat']['sha256']:raise ValueError('NEA')
    rows=[]
    with src.open()as fo:
        for x in csv.DictReader(fo):
            if x['hostname']=='GJ 649' or x['tic_id']=='TIC 236743275':rows.append({k:x[k]for k in terms})
    if {r['pl_name']for r in rows}!={'GJ 649 b'}:raise ValueError('other claim')
    write(f,rows)
    systems=[]
    for v in rows:
        a=list(map(num,[v['st_rad'],v['st_mass'],v['st_teff']]))
        if all(np.isfinite(a)):systems.append(('NEA '+v['pl_orbper'],*a))
    systems.extend([('DR1',.496,.499,3782.),('CLS',.502,.53,3807.2)])
    estimates=[]
    for source,r,m,t in systems:
        p=hz(r,m,t)
        estimates.append(dict(source=source,mass=m,radius=r,temperature=t,inner=p[0],runaway=p[1],maxgreen=p[2],outer=p[3]))
    write(U/'stellar.csv',estimates)
    print(len(rows),max(x['inner']for x in estimates),min(x['outer']for x in estimates))
if __name__=='__main__':gather()
