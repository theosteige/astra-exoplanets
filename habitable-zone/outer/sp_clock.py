"""Diagnostic only. Audit absolute control phase and calendar alternatives using D data."""
from sp_summary import *
def clock(s,other):
    days,j,k=np.intersect1d(s.night,other.night,return_indices=True)
    x=build(s);y=build(other)
    def slope(a):
        b=baseline(a.s)
        A=whiten(a.L,b);Y=whiten(a.L,a.y)
        sol=np.linalg.lstsq(A,Y,rcond=None)[0];var=np.linalg.pinv(A.T@A)*a.scale**2
        u=365.25/np.ptp(a.t)
        return sol[1]*u,np.sqrt(var[1,1])*u
    v1,e1=slope(x);v2,e2=slope(y)
    v=x.r[j]*x.L[j];w=y.r[k]*y.L[k]
    return dict(star=s.star,n=len(days),ccf_kms=other.center*.001,raw_rho=np.corrcoef(s.y[j],other.y[k])[0,1],
                controlled_rho=np.corrcoef(v,w)[0,1],arv_yr=v1,sarv=e1,ccf_yr=v2,sccf=e2)
def phase(s):
    out=[]
    for row in catalog(s.star):
        if s.star!='GJ4274':continue
        p=num(row['pl_orbper']);epoch=num(row['pl_tranmid'])
        a=build(s,skip=row['pl_name']);d=(s.t-epoch)*(2.*np.pi/p)
        H=np.c_[-np.sin(d),np.cos(d)];A=project(a,H);beta=np.linalg.lstsq(A,a.r,rcond=None)[0]
        e=a.r-A@beta;cov=np.linalg.inv(A.T@A)*(e@e)/(a.dof-2.)
        ph=np.arctan2(beta[1],beta[0])/(2.*np.pi)
        g=np.array([-beta[1],beta[0]])/(beta@beta)/(2.*np.pi);se=np.sqrt(g@cov@g)
        amp=np.linalg.norm(beta);signed_k,err,z=signed(a,-np.sin(d))
        out.append(dict(star=s.star,pipe=s.pipe,planet=row['pl_name'],P=p,epoch=epoch,
                   amplitude=amp,k_at_nominal=signed_k,se=err,z=z,phase_nominal=ph,phase_inverted=ph%1.-.5,
                   phase_se=se,period_error_cycles=ephemeris(row,s.t)))
    return out
def compare_annual(s):
    p=gridperiods(s);a=build(s);w=grid(a,p);j=np.argmax(w.gain);top=p[j]
    d=direction(s.t,top,w.phase[j]);h=project(a,d);h=h/np.linalg.norm(h)
    out=[]
    for k,day in [('year',365.2568983),('lunar',29.530589),('sidereal',.9972696),('civil',1.)]:
        for n in (range(1,33)if k=='year'else [.5,1.,2.,3.]):
            per=day/n;B=project(a,signal(s.t,per))
            F=np.linalg.svd(B,full_matrices=False)[0];d0=F.T@h
            rho=np.linalg.norm(d0);g=F.T@a.r;v=h-F@d0;norm=np.linalg.norm(v)
            residual=a.r-F@g;gain=(v@residual)**2/(norm*norm)
            z=(v@residual)/norm/np.sqrt((residual@residual-gain)/(a.dof-3.))
            out.append(dict(star=s.star,alternative=k,harmonic=n,alternative_days=per,P=top,
                   beat=np.ptp(s.t)*abs(1./top-1./per),correlation=rho,frac=(g@g)/a.rss,
                   conditional_z=z,top_frac=w.fraction[j]))
    return out
def run():
    rows,idx=load();sources=aseries(rows,idx)
    clocks=[];phases=[];annual=[]
    for name,s in sources.items():
        other,_=series(rows,idx,name,'ccf')
        if other is not None:clocks.append(clock(s,other))
        if name=='GJ4274':
            for pipe in PIPELINES:phases+=phase(series(rows,idx,name,pipe)[0])
        if name in PLAN[:5]:annual+=compare_annual(s)
    write(SP/'clock.csv',clocks);write(SP/'conjunction.csv',phases);write(SP/'calendar.csv.gz',annual)
    for z in phases:
        if z['pipe']in ('primary','ccf'):print(z['planet'],z['pipe'],np.round([z['phase_nominal'],z['phase_inverted'],z['phase_se']],4))
    for name in PLAN[:5]:
        z=max((z for z in annual if z['star']==name),key=lambda z:z['correlation'])
        print(name,z['alternative'],z['harmonic'],np.round([z['alternative_days'],z['correlation'],z['conditional_z']],4))
if __name__=='__main__':run()
