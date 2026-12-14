"""GJ 649 coordinates and preexisting product labels. No RV or timing columns."""
from gp_guard import *
U=Path('harpn649');NAME='GJ 649';TIC=236743275;ID=4572835535272627712
def sky():
    if(U/'stars.csv').exists()or(U/'time_lock.json').exists():raise ValueError('sealed')
    U.mkdir(exist_ok=True)
    a,=[r for r in read('outerrv/ps.csv.gz')if r['hostname']==NAME]
    if a['tic_id']!='TIC '+str(TIC)or a['gaia_dr3_id']!='Gaia DR3 '+str(ID)or a['hip_name']!='HIP 83043':raise ValueError('NEA')
    attrs='tic source_id ra16 dec16 pmra pmdec name_2mass ruwe tmag ipd_frac_multi_peak parallax'.split()
    v=pq.read_table(H/'data/index/local.parquet',columns=attrs,filters=[('source_id','=',ID)],use_threads=False).to_pylist()
    x,=[r for r in v if int(r['tic'])==TIC]
    near=min(angle(x,num(a['ra']),num(a['dec']),yr)for yr in (2000.,2016.))
    if near>3.:raise ValueError('GCNS')
    cam,=pq.read_table('../rv_neon/data/carmenes_objects.parquet',columns='carmenes_id name nobs nspect mass radius teff p_rot ra dec'.split(),filters=[('carmenes_id','=','J16581+257')],use_threads=False).to_pylist()
    sep=min(angle(x,num(cam['ra']),num(cam['dec']),yr)for yr in (2000.,2016.))
    if sep>3. or int(cam['nobs'])!=55:raise ValueError('VIS')
    names=[NAME,'GJ649','Gl649','Gl 649','Gliese 649','Gliese649','HIP 83043','hip83043','J16581+257',cam['name'],'2MASS J'+x['name_2mass'],'TIC '+str(TIC),'Gaia DR3 '+str(ID)]
    names.extend(['TIC '+str(w['tic'])for w in v if w['tic']!=TIC])
    mass,r,t=map(num,(a['st_mass'],a['st_rad'],a['st_teff']))
    limits=hz(r,mass,t);pr=np.sqrt(limits[0]*limits[3])
    point=dict(hostname=NAME,target_name='Gl649',ra=x['ra16'],dec=x['dec16'],sy_pmra=x['pmra'],sy_pmdec=x['pmdec'],hd_name='',hip_name=a['hip_name'],st_mass=mass,st_rad=r,st_teff=t,st_rotp=a['st_rotp'],aliases='|'.join(names),tm=x['name_2mass'],**x)
    point.update(pin=limits[0],pgh=limits[1],pmg=limits[2],pout=limits[3],K3=K(3.,pr,mass),K10=K(10.,pr,mass))
    write(U/'stars.csv',[point]);jwrite(U/'identity.json',dict(utc=now(),nea=a,alternate=v,CARMENES=cam,delta_nea=float(near),delta_vis=float(sep)))
    print(point['aliases'],limits)
def protect():
    import gp_guard
    gp_guard.G=U
    baseline=xm_guard.extras
    def extra():
        yield from baseline()
        yield 'GP',xm_guard.fieldlist(Path('gaps/stars.csv'),'tic source_id ra16 dec16 pmra pmdec'.split())
    xm_guard.extras=extra
    gp_guard.audit()
if __name__=='__main__':
    if sys.argv[1]=='sky':sky()
    elif sys.argv[1]=='audit':protect()
    else:raise ValueError('scope')
