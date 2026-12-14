"""Static identifiers and catalog aliases of two unallocated SPIRou hosts. No exposures or epochs."""
from jr_guard import *
import jr_guard
from sp_positions import pos,dist
U=Path('pairir')
G='Gl 445';T='TOI-2120'
SPECS={G:('Gl445','358615829','1129149723913123456','GJ 445|GJ445|GL445|Gliese 445|Gl445|J11476+786|HIP 57544'),T:('TOI2120','389900760','513299860904522752','TOI2120|TOI-2120|TOI 2120')}
def make():
    p=U/'stars.csv'
    if (U/'time_lock.json').exists()or p.exists():raise ValueError('prior')
    U.mkdir(exist_ok=True);q=[];g=[]
    parents=read('spirou/guard.csv')
    for star,(label,tic,sid,alias)in SPECS.items():
        a,=[z for z in parents if z['target_name']==label];assert a['tic']==tic and a['source_id']==sid and not a['block']and a['prior_IR']=='0'
        origin=pq.read_table(H/'data/index/local.parquet',columns='tic source_id ra16 dec16 pmra pmdec name_2mass ruwe tmag ipd_frac_multi_peak parallax'.split(),filters=[('tic','=',int(tic))],use_threads=False).to_pylist()
        r,=[t for t in origin if str(t['source_id'])==sid];assert r['name_2mass']==a['tm']
        if max(dist(pos(a,k),pos(r,k))for k in (1991.,2000.,2016.,2027.))>1.:raise ValueError('coordinates')
        mass,rad,temp=map(num,[a['mass'],a['radius'],a['teff']]);m2,r2,t2=(.255,.264,3360.)if star==G else(.211,.245,3131.)
        lo,inner,outer,hi=hz(rad,mass,temp);z1,z2,z3,z4=hz(r2,m2,t2)
        names=alias+'|TIC '+tic+'|2MASS J'+a['tm']+'|Gaia DR3 '+sid
        q.append(dict(hostname=star,target_name=label,aliases=names,hip_name='HIP 57544'if star==G else'',hd_name='',tm=a['tm'],ra=r['ra16'],dec=r['dec16'],sy_pmra=r['pmra'],sy_pmdec=r['pmdec'],**r,st_mass=mass,st_rad=rad,st_teff=temp,alt_m=m2,alt_r=r2,alt_t=t2,pin=lo,pgh=inner,pmg=outer,pout=hi,alt_pin=z1,alt_pout=z4,K3=num(a['K3']),K10=num(a['K10']),n_obs=a['n_obs'],span=a['span'],passes=a['passes'],min_sep=a['dmin'],prior=a['prior'],campaign=a['campaign']))
        for noise in (4.,6.,9.,12.):
            for f in [.6,.4]:
                n=int(num(a['n_obs'])/4*f);sn=np.sqrt(n/2.)/noise
                g.append(dict(host=star,noise=noise,fraction=f,n_prior=n,z3=num(a['K3'])*sn,z10=num(a['K10'])*sn))
    write(p,q);write(U/'proxy.csv',g)
    for v in q:print(v['hostname'],v['tic'],v['source_id'],v['min_sep'],v['pin'],v['pout'])
def audit():
    jr_guard.J=U;prev=xm_guard.extras
    def latest():
        yield from prev()
        yield 'JR-8',xm_guard.fieldlist(Path('novelrv/stars.csv'),'tic source_id ra16 dec16 pmra pmdec'.split())
    xm_guard.extras=latest;jr_guard.audit()
if __name__=='__main__':
    if sys.argv[1]=='stars':make()
    elif sys.argv[1]=='audit':audit()
    else:raise ValueError('mode')
