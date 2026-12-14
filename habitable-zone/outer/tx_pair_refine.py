"""Direct two-clock nonlinear least squares. Illustrative fits, not mass posteriors."""
from tx_pair import *
RAD=.677805;WIDTH=np.array([174.82,166.24])
def extra(par):
    t1,p1,t2,p2,m,q,x,y,h,k=par;es=np.array([math.hypot(x,y),math.hypot(h,k)])
    p=np.array([p1,p2]);axes=((MASS+np.array([m,m+q])/332946.)*(p/365.2568983)**2)**(1./3.)
    hill=.5*sum(axes)*((m+q)/(3.*MSTAR))**(1./3.)
    gap=(axes[1]*(1.-es[1])-axes[0]*(1.+es[0]))/hill
    widths=(p*1440./math.pi)*(RAD/(215.03215567*axes))*np.sqrt(1.-es*es)/(1.+np.array([x,h]))
    impacts=np.sqrt(np.maximum(0.,1.-(WIDTH/widths)**2))
    incl=90.-np.rad2deg(np.arcsin(impacts*RAD/(215.03215567*axes)*(1.+np.array([x,h]))/(1.-es**2)))
    return es,gap,widths,impacts,incl,hill/axes[0]
def refine(start,m1,m2,steps=65,maxcalls=30):
    per,n,obs,sig,ids=data();mask=ids==0
    scale=np.r_[.02,.005,.02,.005,.1,.1,.1,.1]
    cen=np.r_[per,np.zeros(4)]
    def decode(x):return np.r_[cen[:4]+scale[:4]*x[:4],m1,m2,.1*x[4:]]
    def obj(x):
        p=decode(x)
        try:t,u,d=arrivals(p,steps)
        except ValueError:return np.full(len(obs)+5,1.e6)
        model=np.where(mask,t[124+n],u[124+n])
        if not np.all(np.isfinite(model)):return np.full(len(obs)+5,1.e6)
        es,gap,w,b,inc,hill=extra(p)
        return np.r_[(model-obs)*1440./sig,np.maximum(0.,WIDTH-w)*.62,np.maximum(0.,es-.39)*100.,max(0.,3.55-gap)*10.]
    z=(np.r_[start[:4],start[6:]]-cen)/scale
    bounds=np.r_[12.,13.,12.,14.,4.8,4.8,4.8,4.8]
    fit=least_squares(obj,np.clip(z,-bounds*.99,bounds*.99),bounds=(-bounds,bounds),max_nfev=maxcalls,diff_step=3.e-6,ftol=5.e-7,xtol=1.e-6,x_scale='jac')
    return (fit.fun@fit.fun,decode(fit.x))
def run():
    cases=read(X/'pairs.csv');base={int(float(r['m2'])):np.array([float(r[k])for k in ['t1','p1','t2','p2','m1','m2','e1x','e1y','e2x','e2y']])for r in cases}
    estimates=[];details=[]
    per,n,obs,sig,ids=data();mask=ids==0
    for m1,m2 in [(8.,40.),(8.,20.),(8.,12.),(8.,8.),(4.,16.),(4.,8.),(12.,12.)]:
        fits=[]
        for k in [5,10,20,40,80,160]:
            fit=refine(base[k],m1,m2,steps=56,maxcalls=24);fits.append(fit)
        val,z=min(fits,key=lambda v:v[0]);val,z=refine(z,m1,m2,steps=112,maxcalls=40)
        a=extra(z);es,gap,w,b,inc,hill=a
        pk=[]
        for steps in [160,240]:
            u,v,d=arrivals(z,steps);pk.append(np.where(mask,u[124+n],v[124+n]))
        fit=pk[-1];dev=(fit-obs)*1440.;chi=np.sum((dev/sig)**2)
        _,_,long=arrivals(z,88,1400)
        row=dict(m1=m1,m2=m2,t1=z[0],p1=z[1],t2=z[2],p2=z[3],e1x=z[6],e1y=z[7],e2x=z[8],e2y=z[9],e1=es[0],e2=es[1],gap=gap,min_hill=long[0]/hill,max_width1=w[0],max_width2=w[1],impact1=b[0],impact2=b[1],inc1=inc[0],inc2=inc[1],chi=chi,max_abs_min=max(abs(dev)),convergence_sec=max(abs(pk[1]-pk[0]))*86400.)
        times=[dict(m1=m1,m2=m2,planet=j+1,cycle_n=k,prior=int(k<0),observed=t+2457000.,predicted=u+2457000.,resid_min=q,sigma_min=s)for j,k,t,u,q,s in zip(ids,n,obs,fit,dev,sig)]
        estimates.append(row);details.extend(times)
        print('joint',*[round(float(row[k]),3)for k in ['m1','m2','chi','gap','min_hill','e1','e2','max_width1','max_width2','inc1','inc2','convergence_sec']],flush=True)
        write(X/'joint_pairs.csv',estimates);write(X/'joint_times.csv',details)
if __name__=='__main__':run()
