"""Limb-darkened check of competing nontransiting geometries on the discovery flux.
Numerically integrate radial annuli and a two-minute rectangular exposure.
"""
from tt_view import *
GN,GW=np.polynomial.legendre.leggauss(28)
XT,XW=np.polynomial.legendre.leggauss(5);XW*=.5
Z=np.r_[np.linspace(0.,.80,161),np.linspace(.8005,1.08,560)]
def occult(k,u,v):
    lo=np.maximum(0.,Z-k);hi=np.minimum(1.,Z+k);w=np.maximum(0.,hi-lo)*.5
    r=lo[:,None]+w[:,None]*(1.+GN)
    z=Z[:,None]
    cost=(z*z+r*r-k*k)/np.maximum(1.e-18,2.*z*r)
    arc=2.*np.arccos(np.clip(cost,-1.,1.))
    mu=np.sqrt(np.maximum(0.,1.-r*r));I=1.-u*(1.-mu)-v*(1.-mu)**2
    return 1.e6*(w*((r*I*arc)@GW))/(np.pi*(1.-u/3.-v/6.))
def test():
    for k in [.031,.039,.05]:
        grid=occult(k,0.,0.)
        assert abs(grid[0]/(k*k*1.e6)-1.)<1.e-12
        assert max(abs(grid[(Z>=.11)&(Z<.92)]/(k*k*1.e6)-1.))<1.e-4
        assert max(abs(grid[Z>1.061]))<1.e-15
def score(vs,blocks,aperture,law):
    u,v=law
    times=[];imp=[];vel=[];res=[];sl=[];quad=[];trend=[];idx=[];err=[]
    for i,(b,q)in enumerate(zip(blocks,vs)):
        assert int(q['cycle'])==b.cycle
        delay=float(q['dt_pred']);p=b.p if aperture=='PDC'else b.s
        sig=b.sp if aperture=='PDC'else b.ss;X=np.column_stack([np.ones_like(b.x),b.x,b.x*b.x])
        r=p-X@(b.mp@(X.T@p));keep=abs(b.x*b.lim-delay)<135.
        tm=b.x[keep]*b.lim-delay
        times.extend(tm);imp.extend([float(q['impact'])]*len(tm));vel.extend([float(q['speed'])]*len(tm))
        trend.extend([b.cycle/60.]*len(tm));res.extend(r[keep]);sl.extend(b.x[keep]);idx.extend([i]*len(tm));err.extend([sig]*len(tm));quad.append(b.mp)
    t=np.array(times);x=np.array(sl);kk=np.array(idx);bm=np.array(imp);vs=np.array(vel);nn=np.array(trend);y=np.array(res);sigma=np.array(err)
    C=np.stack(quad);w=1./sigma**2;si=np.array([b.sp if aperture=='PDC'else b.ss for b in blocks])
    def f(par):
        radius,alpha,beta=par
        arg=t[:,None]+XT-alpha-beta*nn[:,None]
        z=np.sqrt(bm[:,None]**2+(vs[:,None]*arg)**2)
        deficit=np.interp(z,Z,occult(radius*.001,u,v))@XW
        # Project the finite-planet deficit in exactly the same weighted
        # quadratic subspace used to detrend each full segment.
        M=np.column_stack([np.bincount(kk,weights=deficit*x**j,minlength=len(blocks))for j in range(3)])
        loss=2.*np.sum(w*deficit*y)+np.sum(w*deficit*deficit)-np.einsum('ij,ijk,ik,i->',M,C,M,1./si**2)
        return loss
    opt=minimize(f,[38.,0.,0.],method='L-BFGS-B',bounds=[(24.,54.),(-10.,10.),(-12.,12.)],options={'eps':.00015,'ftol':1.e-11,'maxiter':120})
    if not opt.success:
        alt=minimize(f,opt.x,method='Powell',bounds=[(24.,54.),(-10.,10.),(-12.,12.)],options={'xtol':1.e-5,'ftol':1.e-9,'maxiter':150})
        if alt.success and alt.fun<=opt.fun+1.e-4:opt=alt
    return dict(u1=u,u2=v,aperture=aperture,likelihood_gain=-opt.fun,fit_k=opt.x[0]*.001,offset=opt.x[1],trend=opt.x[2],success=int(opt.success))
def run():
    test();row,blocks=get_inputs()
    reps=read(V/'inclined.csv');times=read(V/'inclined_events.csv');output=[]
    for law in [(.35,.25),(.25,.14),(.49,.19)]:
        for ap in ['PDC','SAP']:
            block=[]
            for rep in reps:
                v=[q for q in times if q['index']==rep['index']]
                z=score(v,blocks,ap,law)
                block.append(dict(index=rep['index'],p2=rep['p2'],m2=rep['m2'],**z))
            best0=max(x['likelihood_gain']for x in block)
            for x in block:x['delta']=x['likelihood_gain']-best0
            output.extend(block);print(law,ap,[(x['index'],round(float(x['delta']),2),x['success'])for x in block],flush=True)
            write(V/'limb.csv',output)
if __name__=='__main__':run()
