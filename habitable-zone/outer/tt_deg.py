"""Construct explicit, competing dynamical explanations of the TTV sinusoid.
These are fits to the observed modulation, not a mass inference. Each has a
free inner linear ephemeris and assumes near-coplanar edge-on motion.
"""
from tt_orbit import *
from tt_chop import best
from scipy.optimize import minimize
def fit_fixed(b,diff,start):
    M=np.column_stack([np.ones(len(b.n)),b.n/60.])
    c=np.linalg.lstsq(M,diff,rcond=None)[0]
    dt=diff-M@c
    st=np.linalg.lstsq(M,start-dt,rcond=None)[0]
    def obj(x):
        g,dep,grad,v=b.eval(dt+M@x)
        return -.5*g,-.5*(M.T@grad)
    res=minimize(obj,st,jac=True,method='L-BFGS-B',bounds=[(r-25.,r+25.)for r in st],options={'ftol':1e-13})
    shift=dt+M@res.x;g,dep,grad,values=b.eval(shift)
    return NS(gain=g,dep=dep,shift=shift,coeff=res.x-c,cycles=b.n)
def geometry(a,inner):
    rr,m,ex,ey,h,k,lam=a;alpha=(rr*rr*(SEM+inner+m)/(SEM+inner))**(1./3.)
    e,f=math.hypot(ex,ey),math.hypot(h,k)
    rh=(1.+alpha)*.5*((m+inner)/(3.*SEM))**(1./3.)
    # Observer on positive x. omega measured from this direction.
    top=195.7*math.sqrt(max(.001,1.-e*e))/(1.+ex)
    impact=math.sqrt(max(0.,1.-(182./top)**2))
    ratio=alpha*((1.-f*f)/(1.+h))/((1.-e*e)/(1.+ex))
    return dict(e1=e,e2=f,radial_hill=(alpha*(1.-f)-1.-e)/rh,central_fwhm=top,impact_proxy=impact,coplanar_b2=impact*ratio,a_ratio=alpha,hill=rh)
def evaluate(my,r,n,goal,inner,steps=56):
    R,mass,my1,my2,my3,my4,lam=my
    gg=geometry(my,inner)
    pad=np.array([max(0.,gg['e1']-.27)*280.,max(0.,gg['e2']-.36)*260.,max(0.,3.7-gg['radial_hill'])*4.,max(0.,186.-gg['central_fwhm'])*.55])
    try:y=simulate(my,n,steps,inner)
    except ValueError:return np.full((len(n)+4),1e4)
    return np.r_[r@(y-goal)/8.,pad]
def example(j,sign,mass,inner,n,goal,freq,rng,trials=140,steps=54):
    M=np.column_stack([np.ones(len(n)),n]);r=np.eye(len(n))-M@np.linalg.pinv(M)
    R0=j/(1.+sign*freq);dr=R0*.0085
    def pars(x):return np.r_[R0+x[0]*dr,mass,x[1:]]
    def res(x):return evaluate(pars(x),r,n,goal,inner,steps)
    bound=np.array([.99,.36,.36,.43,.43,4.*math.pi]);best0=[]
    for k in range(trials):
        m1=rng.uniform(0.,.21);m2=rng.uniform(.015,.33);w1,w2,lam=rng.uniform(-np.pi,np.pi,3)
        x=np.array([rng.uniform(-.23,.23),m1*math.cos(w1),m1*math.sin(w1),m2*math.cos(w2),m2*math.sin(w2),lam])
        z=res(x);best0.append((float(z@z),k,x))
    fits=[]
    for _,k,x in sorted(best0)[:2]:
        z=least_squares(res,x,bounds=(-bound,bound),jac='2-point',diff_step=2.e-5,max_nfev=47,ftol=1e-6,xtol=1e-5)
        fits.append((float(z.fun@z.fun),z.x))
    return pars(min(fits,key=lambda r:r[0])[1])
def run():
    r,blocks=get_inputs();q,x=best();d=surface(blocks,float(q['width']),float(q['ingress']))
    pdc=curve(d);raw=curve(d,2);la=curve(d,4)
    orig=estimate(pdc,x);o_raw=estimate(raw,x);o_line=estimate(la,x)
    cc=np.arange(-60.,61.);goal=offsets(x,cc)[0]
    select=np.arange(-60,61,2);target=offsets(x,select)[0]
    output=[];series=[]
    machines=[(j,s,m,7.)for m in [9.,2.5,20.]for j in [2,3,4]for s in [1,-1]]
    for k,(j,s,mass,inner)in enumerate(machines):
        rng=np.random.default_rng(776822+k)
        a=example(j,s,mass,inner,select,target,x[-1]/120.,rng)
        geom=geometry(a,inner);M=np.column_stack([np.ones(len(cc)),cc])
        delta=simulate(a,cc,192,inner);err=delta-goal;err-=M@np.linalg.lstsq(M,err,rcond=None)[0]
        err2=delta-simulate(a,cc,128,inner);err2-=M@np.linalg.lstsq(M,err2,rcond=None)[0]
        dy=simulate(a,d.n,192,inner)
        one=fit_fixed(pdc,dy,orig.shift);two=fit_fixed(raw,dy,o_raw.shift);three=fit_fixed(la,dy,o_line.shift)
        ext=np.arange(-800,801);long,dist=simulate(a,ext,64,inner,True)
        period=P+one.coeff[1]/(60.*1440.);p2=a[0]*period
        row=dict(index=k,j=j,s=s,inner=inner,mass=mass,p1=period,p2=p2,R=a[0],ex1=a[2],ey1=a[3],ex2=a[4],ey2=a[5],lambda2=a[6],**geom,
                 rms_minutes=np.sqrt(np.mean(err**2)),peak_minutes=np.max(abs(err)),rms_numeric_seconds=60.*np.sqrt(np.mean(err2**2)),fit_pdc=one.gain-orig.score,fit_raw=two.gain-o_raw.score,fit_affine=three.gain-o_line.score,
                 min_separation_hill_1600=dist[0]/geom['hill'],max_O_C_minutes_1600=np.max(abs(long-np.polyval(np.polyfit(ext,long,1),ext))),shift_at0=one.coeff[0])
        output.append(row)
        for i,c in enumerate(d.n):series.append(dict(index=k,sector=d.sec[i],cycle=c,shift=one.shift[i],sine_min=orig.shift[i]))
        write(V/'examples.csv',output);write(V/'examples_events.csv',series)
        print(k,j,s,mass,*[round(float(row[v]),3)for v in ['p2','e1','e2','radial_hill','rms_minutes','fit_pdc','fit_raw','fit_affine','rms_numeric_seconds']],flush=True)
if __name__=='__main__':run()
