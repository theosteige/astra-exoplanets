"""Exploratory D-only failure checks. No adaptive tests or claims."""
from hx_search import *
from hx_confirm import DS
def annual(D):
    # Built-in solar-system ephemeris, no download. Rotation is a low-order sidereal approximation.
    from astropy.time import Time
    from astropy.coordinates import get_body_barycentric_posvel
    from astropy import units as u
    from astropy.utils import iers
    from astropy.utils.data import conf as files
    iers.conf.auto_download=False;files.allow_internet=False
    ans=[]
    for key in SELECTION:
        s=collect(D,key);s=cut(s,s.inst=='HIRES')
        a=next(x for x in hosts()if x['id']==key)
        z=[r for r in D['new25']if r['id']==key]
        m=np.array([num(r['MJD'])+.5*num(r['ExpTime'])/86400. for r in z]);b=np.array([num(r['BJD'])for r in z])
        valid_time=np.asarray([num(r['ExpTime'])>0 for r in z]);gap=(b-m-2400000.5)*86400.
        nm=Time(m,format='mjd',scale='utc');ephem=get_body_barycentric_posvel('earth',nm)
        co=pos(a,2016.);delta=(b-nm.tdb.jd)*86400.-ephem[0].xyz.to_value(u.m).T@co/299792458.
        t=Time(s.t,format='jd',scale='tdb');v=get_body_barycentric_posvel('earth',t)[1].xyz.to_value(u.m/u.s).T
        lon=np.deg2rad(280.46061837+360.98564736629*(t.utc.jd-2451545.)-155.4783)
        top=465.1*np.cos(np.deg2rad(19.8283))*np.column_stack([-np.sin(lon),np.cos(lon),np.zeros(len(lon))])
        alpha=np.deg2rad(num(a['ra16']));dec=np.deg2rad(num(a['dec16']))
        tangent=np.array([[-np.sin(alpha),np.cos(alpha),0],[-np.cos(alpha)*np.sin(dec),-np.sin(alpha)*np.sin(dec),np.cos(dec)]]).T
        h=-np.sin(2*np.pi*(s.t-B0[key])/INNER[key])
        for label,X in [('intercept',np.empty((len(s.t),0))),('year',signal(s.t,YEAR)),('year+half',np.c_[signal(s.t,YEAR),signal(s.t,YEAR/2)]),('ecliptic',v[:,:2]),('tangent',v@tangent),('tangent+rotation',(v+top)@tangent),('free-3d',v+top)]:
            A=np.c_[np.ones(len(s.y)),X,h]
            beta=np.linalg.lstsq(A,s.y,rcond=None)[0];resid=s.y-A@beta;scatter=np.std(resid)
            cov=np.linalg.pinv(A.T@A)*sum(resid**2)/(len(resid)-len(beta));se=np.sqrt(cov[-1,-1])
            ans.append(dict(id=key,model=label,n=len(s.t),std=np.std(s.y),scatter=scatter,control=beta[-1],se=se,z=beta[-1]/se,annual_amp=np.linalg.norm(beta[1:3])if label.startswith('year')else'',n_positive_duration=sum(valid_time),obs_gap_s=np.median(gap[valid_time]),utc_mid_mad_s=medscatter(gap[valid_time]),bjd_difference_med_s=np.median(delta[valid_time]),bjd_difference_mad_s=medscatter(delta[valid_time]),bjd_difference_absmax_s=max(abs(delta[valid_time]))))
    return ans
def other_checks(D):
    out=[]
    for key in SELECTION:
        s=collect(D,key);pick=next(r for r in read(HXR/'result/gates.csv')if r['id']==key);q=num(pick['P'])
        for label in sorted(set(s.inst)):
            u=cut(s,s.inst==label)
            if len(u.t)<19:continue
            for mode in ('basic','main','annual'):
                if len(u.t)-np.linalg.matrix_rank(nuisance(u,mode))<8:
                    out.append(dict(id=key,inst=label,mode=mode,n=len(u.t),known='',known_se='',known_z='',leading_fixed=q,free_K='',free_z='',best_P='',best_K='',best_z='insufficient_dof'));continue
                a=fitset(u,mode,True);h=-np.sin(2*np.pi*(u.t-B0[key])/INNER[key]);amp,se,z=signed(a,h)
                f=fitset(u,mode);x=point(f,q);P=scan_grid(u);b=grid(f,P);best=point(f,P[np.argmax(b.gain)])
                out.append(dict(id=key,inst=label,mode=mode,n=len(u.t),known=amp,known_se=se,known_z=z,leading_fixed=q,free_K=x['A'],free_z=x['raw_z'],best_P=best['P'],best_K=best['A'],best_z=best['raw_z']))
    return out
def boundary(D):
    s=collect(D,ID2);out=[]
    for label,q in [('all',np.ones(len(s.t),bool)),('HIRES',s.inst=='HIRES'),('ESPRESSO',s.inst=='ESPRESSO'),('both',s.inst!='HARPS')]:
        u=cut(s,q)
        for m in ['main','basic','noactiv']:
            w=fitset(u,m);x=point(w,198.5)
            out.append(dict(id=ID2,instrument=label,mode=m,span=np.ptp(w.t),**x))
    return out
def supplement(dest):
    D=check_outputs(DS,'discovery')
    if not {2456196.12775,2456203.09433,2456290.09917,2456325.97211,2456326.96973}<={num(r['BJD'])for r in D['new25']if r['id']==ID1}:raise ValueError('literature duplicate')
    dest.mkdir(exist_ok=True)
    if any(dest.iterdir()):raise FileExistsError
    for name,output in [('annual',annual(D)),('instrument',other_checks(D)),('boundary',boundary(D))]:
        write(dest/(name+'.csv'),output);print(name,len(output))
if __name__=='__main__':supplement(HXR/'diagnostics')
