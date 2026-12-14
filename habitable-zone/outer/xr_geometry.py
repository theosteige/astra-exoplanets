"""Aggregate, activity-blind signal scale. No observation dates or measurements."""
from xr_static import *
from jr_guard import K
EARTH=332946.
def separation(star,near,q,outer=False):
    m=num(star['st_mass']);M=num(near['pl_bmasse']);e=num(near['pl_orbeccen'])
    ratio=4.*((M+q)/(3.*m*EARTH))**(1./3.)
    scale=((1.+ratio+e)/(1.-ratio)if not outer else(1.-ratio-e)/(1.+ratio))**1.5
    return num(near['pl_orbper'])*scale
def domain(s,orbits):
    o={x['pl_name'].split()[-1]:x for x in orbits if x['hostname']==s['hostname']and x['default_flag']=='1'}
    a=max(num(s['pin']),separation(s,o['c'],10.))
    b=num(s['pout'])
    if s['tic']=='159019691':b=min(b,separation(s,o['b'],10.,True))
    if not b>a:raise ValueError('closed interval')
    return a,b
def geometry():
    out=[];orbits=read(XR/'orbits.csv')
    for s in read(XR/'stars.csv'):
        a,b=domain(s,orbits);m=num(s['st_mass']);q=np.sqrt(a*b)
        for tag,n in [('D',742),('R',314)]if s['tic']=='159019691'else[('D',291),('R',176)]:
            for fraction in (.4,.65,.85):
                for noise in (1.2,1.7,2.5):
                    n_eff=n*fraction;z=np.sqrt(n_eff/2.)/noise
                    out.append(dict(star=s['hostname'],pool=tag,records=n,fraction=fraction,fixed_noise=noise,lo=a,hi=b,P=q,near_K10=K(10.,a,m),far_K10=K(10.,b,m),K10=K(10.,q,m),z3=K(3.,q,m)*z,z10=K(10.,q,m)*z))
    return out
if __name__=='__main__':
    available();f=XR/'conditional.csv'
    if f.exists():raise ValueError('frozen')
    d=geometry();write(f,d)
    for r in d:
        if r['fraction']==.65 and r['fixed_noise']==1.7:print(r['star'],r['pool'],np.round([r[k]for k in ['lo','hi','K10','z3','z10']],4))

