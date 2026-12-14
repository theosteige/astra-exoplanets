"""Run the inherited 188+ guard inventory and additional history masks on the two XR positions."""
from ro_guard import *
from xr_static import *
import ro_guard
NAMES={'HD 99492':'HD99492|HD 099492|HD099492|HIP55848|HIP 55848|83 Leonis B|83 Leo B|GJ 429 B|Gl 429 B|GJ429B|83LeoB|BD+03 2503|G 10-23|NLTT 27399|WDS J11268+0301B',
'HD 164922':'HD164922|HIP 88348|HIP88348|Gl 9613|GJ 9613|GJ 700.2|Gl 700.2|BD+26 3151|WDS J18025+2619A'}
def stars():
    available()
    if (XR/'stars.csv').exists():raise ValueError('sealed')
    cats=read(H/'results/ps_compact.csv');p=read(XR/'orbits.csv');labels=[];prior=[];extent=[]
    for n,(tic,gid,short)in STARS.items():
        rows=[x for x in cats if x['hostname']==n]
        ref=[z for z in p if z['hostname']==n]
        if not rows or any(x['gaia_dr3_id'].split()[-1]!=gid or x['tic']!=tic for x in rows):raise ValueError('archive identity')
        t,=pq.read_table(H/'data/index/local.parquet',columns='tic source_id ra16 dec16 pmra pmdec name_2mass ruwe tmag ipd_frac_multi_peak parallax'.split(),filters=[('source_id','=',int(gid))],use_threads=False).to_pylist()
        if t['tic']!=int(tic):raise ValueError('TIC identity')
        if set(x['pl_name']for x in rows)!=set(y['pl_name']for y in ref):raise ValueError('known planet mismatch')
        a=next(x for x in rows if x['pl_name']==n+' b');prior.extend(rows)
        m,r,te=[num(a[k])for k in ('st_mass','st_rad','st_teff')]
        tol=min(float(angle(t,num(a['ra']),num(a['dec']),yr))for yr in (2000.,2016.))
        if tol>3.5:raise ValueError('position')
        aliases='|'.join([n,NAMES[n],'2MASS J'+t['name_2mass'],'TIC '+tic,'Gaia DR3 '+gid])
        u=hz(r,m,te);q=np.sqrt(u[0]*u[3])
        labels.append(dict(hostname=n,target_name=n,ra=t['ra16'],dec=t['dec16'],sy_pmra=t['pmra'],sy_pmdec=t['pmdec'],hd_name=n,hip_name=ref[0]['hip_name'],tm=t['name_2mass'],aliases=aliases,**t,method='NEA PS compact host via b',st_mass=m,st_rad=r,st_teff=te,st_rotp=42.30 if short=='164922'else 43.65,pin=u[0],pgh=u[1],pmg=u[2],pout=u[3],K3=K(3.,q,m),K10=K(10.,q,m),periods='|'.join(x['pl_orbper']for x in rows),sep=tol))
        for z in rows+ref:
            zz=[num(z[k])for k in ('st_rad','st_mass','st_teff')]
            if not np.isfinite(zz).all():continue
            u=hz(*zz)
            extent.append(dict(host=n,orb=z['pl_orbper'],reference=z.get('pl_refname','compact'),r=zz[0],m=zz[1],teff=zz[2],pin=u[0],pgh=u[1],pmg=u[2],pout=u[3]))
    write(XR/'stars.csv',labels);write(XR/'model_spread.csv',extent);write(XR/'archives.csv',prior)
    print('stars',len(labels),len(extent),len(prior),dig(XR/'stars.csv'))
def audit():
    available();ro_guard.RO=XR
    prev=xm_guard.extras
    def add():
        yield from prev()
        for label,path,fields in [('RO','ropes/stars.csv','tic source_id ra16 dec16 pmra pmdec'),('Kp-conservative','../ttv/conservative/pairs.csv','KIC ra dec'),('K2-spectators','../k2/tmp/spectators/nominees.csv','epic tid Gaia ra dec pmra pmdec')]:
            yield label,xm_guard.fieldlist(Path(path),fields.split())
    xm_guard.extras=add;ro_guard.guard()
if __name__=='__main__':
    if sys.argv[1]=='stars':stars()
    elif sys.argv[1]=='audit':audit()
    else:raise ValueError('stage')
