"""Independent 3D integration, with timing and transit geometry for both planets."""
from tx_pair_refine import *
from scipy.integrate import solve_ivp
import tt_view as tv
def orbit(p,flat=False):
    t1,p1,t2,p2,m1,m2,x,y,h,k=p
    tv.MASS=MASS;tv.SEM=MSTAR;tv.P=p1;tv.RSTAR=RAD
    es,gap,w,b,inc,hill=extra(p)
    ecc,omega=math.hypot(h,k),math.atan2(k,h)
    E=math.atan2(-math.sqrt(1.-ecc*ecc)*math.sin(omega),ecc+math.cos(omega))
    lam=omega+E-ecc*math.sin(E)-2.*math.pi*(t2-t1)/p2
    args=np.array([p2/p1,m2,x,y,h,k,lam])
    mi,mq,astar,y0,incl=tv.initial(args,0. if flat else b[0],m1,0. if flat else math.radians(90.-inc[1]))
    def rhs(t,Y):
        a,b,c,d=Y.reshape(4,3);e=c-a
        x=a/(a@a)**1.5;y=c/(c@c)**1.5;z=e/(e@e)**1.5
        dy=np.empty_like(Y);dy[:3]=b;dy[3:6]=-(1.+mi)*x+mq*(z-y)
        dy[6:9]=d;dy[9:12]=-(1.+mq)*y-mi*(z+x)
        return dy
    def inner(t,y):return y[1]*y[4]+y[2]*y[5]
    def outer(t,y):return y[7]*y[10]+y[8]*y[11]
    period=2.*math.pi/math.sqrt(1.+mi);result={}
    for dr,span in [(-1,43),(1,123)]:
        inner.direction=dr;outer.direction=dr
        sol=solve_ivp(rhs,(0.,dr*span*period),y0,method='DOP853',rtol=2.e-12,atol=2.e-12,events=[inner,outer])
        if not sol.success:raise ValueError('numerical orbit failure')
        for j,(T,P)in enumerate([(t1,p1),(t2,p2)]):
            for t,z in zip(sol.t_events[j],sol.y_events[j]):
                if z[6*j]<=0.:continue
                time=t1+t/period*p1;cycl=round((time-T)/P)
                a=z[6*j:6*j+6];impact=astar*math.hypot(a[1],a[2]);speed=astar*math.hypot(a[4],a[5])*period/(p1*1440.)
                width=2.*math.sqrt(max(0.,1.-impact**2))/speed
                result[(j,cycl)]=(time,impact,width)
    return result
def run():
    per,n,obs,sig,ids=data();rows=[];overall=[]
    for r in read(X/'joint_pairs.csv'):
        if float(r['chi'])>20.:continue
        p=np.array([float(r[k])for k in ['t1','p1','t2','p2','m1','m2','e1x','e1y','e2x','e2y']])
        t,u,d=arrivals(p,steps=240)
        control=orbit(p,True);free=orbit(p);dev=[];track=[];impact=[]
        for j,k,a,s in zip(ids,n,obs,sig):
            base=(u if j else t)[124+k]
            pred,b,w=free[j,k];delta=(pred-a)*1440.
            rows.append(dict(m1=p[4],m2=p[5],planet=j+1,n=k,prior=int(k<0),target=a+2457000.,predicted=pred+2457000.,sigma=s,residual=delta,width=w,b=b,planar_check_s=(control[j,k][0]-base)*86400.,inclination_change_s=(pred-base)*86400.))
            dev.append(delta/s);impact.append(b);track.append(abs(control[j,k][0]-base)*86400.)
        overall.append(dict(m1=p[4],m2=p[5],chi3d=sum(z*z for z in dev),maxnorm=max(abs(v)for v in dev),impact_max=max(impact),planar_check_sec=max(track)))
        print(overall[-1],flush=True)
        write(X/'pair3d_events.csv',rows);write(X/'pair3d.csv',overall)
if __name__=='__main__':run()
