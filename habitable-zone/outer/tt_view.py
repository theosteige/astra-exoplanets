"""Evaluate inclined Newtonian alternatives independently with 3D DOP853.
Retain physical sky-plane minima for each orbit and the outer impact parameter.
"""
from tt_deg import *
from scipy.optimize import brentq
AU_RSUN=215.03215567
RSTAR=.593295
def initial(a,impact,inner,tilt):
    ratio,mass,e1x,e1y,e2x,e2y,l=a
    m=inner/SEM;q=mass/SEM
    astar=(MASS*(1.+m)*(P/365.2568983)**2)**(1./3.)*AU_RSUN/RSTAR
    h=math.sqrt(1.-e1x**2-e1y**2);rr=h*h/(1.+e1x);v=math.sqrt(1.+m)/h
    angle=math.asin(impact/(rr*astar))
    def rot(x,y,i):return np.array([x*math.cos(i),y,x*math.sin(i)])
    A=rot(rr,0.,angle);B=rot(-v*e1y,v*(1.+e1x),angle)
    e=math.hypot(e2x,e2y);w=math.atan2(e2y,e2x);M=l-w
    E=brentq(lambda z:z-e*math.sin(z)-M,M-1.1,M+1.1)
    r=(ratio**2*(1.+m+q)/(1.+m))**(1./3.)
    D=np.array([[math.cos(w),-math.sin(w)],[math.sin(w),math.cos(w)]])
    ex,ey=r*D@np.array([math.cos(E)-e,math.sin(E)*math.sqrt(1.-e*e)])
    vx,vy=math.sqrt((1.+m+q)/r)/(1.-e*math.cos(E))*D@np.array([-math.sin(E),math.cos(E)*math.sqrt(1.-e*e)])
    C=rot(ex,ey,tilt)+m/(1.+m)*A;H=rot(vx,vy,tilt)+m/(1.+m)*B
    return m,q,astar,np.r_[A,B,C,H],angle
def trajectory(r,tilt=3.,before=61,after=61):
    a=np.array([float(r[k])for k in ['R','mass','ex1','ey1','ex2','ey2','lambda2']])
    impact=float(r['impact_proxy']);m,q,astar,y0,angle=initial(a,impact,float(r['inner']),math.radians(tilt))
    def rhs(t,Y):
        a,b,c,d=Y.reshape(4,3);e=c-a
        x=a/(a@a)**1.5;y=c/(c@c)**1.5;z=e/(e@e)**1.5
        dy=np.empty_like(Y);dy[:3]=b;dy[3:6]=-(1.+m)*x+q*(z-y);dy[6:9]=d;dy[9:12]=-(1.+q)*y-m*(z+x)
        return dy
    def evt(t,y):return y[1]*y[4]+y[2]*y[5]
    def ext(t,y):return y[7]*y[10]+y[8]*y[11]
    per=2.*math.pi/math.sqrt(1.+m);tt={};b2=[]
    for dr in [-1,1]:
        evt.direction=dr;ext.direction=dr
        out=solve_ivp(rhs,(0.,dr*per*((before if dr<0 else after)+.3)),y0,method='DOP853',rtol=6.e-12,atol=6.e-12,events=[evt,ext])
        if not out.success:raise ValueError('orbit integration')
        for t,y in zip(out.t_events[0],out.y_events[0]):
            if y[0]<=0:continue
            n=round(t/per)
            b=astar*math.hypot(y[1],y[2]);v=astar*math.hypot(y[4],y[5])*per/(1440.*P)
            tt[n]=((t/per-n)*1440.*P,b,v,2.*math.sqrt(max(0.,1.-b*b))/v)
        for t,y in zip(out.t_events[1],out.y_events[1]):
            if y[6]>0:b2.append(astar*math.hypot(y[7],y[8]))
    if any(n not in tt for n in range(-60,61)):raise ValueError('missing conjunction')
    return tt,min(b2),math.degrees(angle)
def run():
    row,blocks=get_inputs();q,x=best();d=surface(blocks,float(q['width']),float(q['ingress']))
    pdc=curve(d);raw=curve(d,2);orig=estimate(pdc,x);o_raw=estimate(raw,x)
    reps=[];visits=[]
    for r in read(V/'examples.csv'):
        if int(r['index'])not in [1,3,5,7,8,13,15,17]:continue
        tr,min_b2,angle=trajectory(r)
        dy=np.array([tr[n][0]for n in d.n]);b=np.array([tr[n][1]for n in d.n]);duration=np.array([tr[n][3]for n in d.n])
        fit1=fit_fixed(pdc,dy,orig.shift);fit2=fit_fixed(raw,dy,o_raw.shift)
        rep=dict(index=r['index'],p2=float(r['p2']),m2=float(r['mass']),inc_inner=90.-angle,inc_outer=87.,mutual=3.-angle,
             min_b2=min_b2,inner_bmean=np.mean(b),inner_bspan=np.ptp(b),inner_Tmean=np.mean(duration),inner_Tspan=np.ptp(duration),
             pdc=fit1.gain-orig.score,sap=fit2.gain-o_raw.score,pdc_depth=fit1.dep,diff_min=np.sqrt(np.mean((fit1.shift-orig.shift)**2)))
        reps.append(rep)
        for j,z in enumerate(d.n):
            visits.append(dict(index=r['index'],cycle=z,sector=d.sec[j],dt_pred=fit1.shift[j],sap_dt=fit2.shift[j],impact=b[j],speed=tr[z][2],width=duration[j]))
        write(V/'inclined.csv',reps);write(V/'inclined_events.csv',visits)
        print(r['index'],*[round(float(rep[k]),4)for k in ['p2','m2','min_b2','inner_bmean','inner_Tmean','inner_Tspan','pdc','sap','diff_min']],flush=True)
if __name__=='__main__':run()
