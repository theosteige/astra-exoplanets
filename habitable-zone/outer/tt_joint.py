"""Unselected common-depth TTV search in the discovery flux, with projected baselines."""
from tt_fit import *
from tt_scan import prepare
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
ID='TT088'
def get_inputs():
    visits,objs=groups()
    row=next(z for z in read(V/'fits.csv')if z['id']==ID);tid=row['tic'];assert len(objs[tid])==1
    seq=get_group(tid,visits);g,ev=events(row,seq,objs[tid])
    assert len(ev)==int(row['nevents'])
    items=[]
    for v in ev:
        _,t,f,s,crowd=next(q for q in seq if q[0]==v.sec);valid=np.isfinite(t+f+s)&(f>0.)&(s>0.)
        x=(t[valid]-(v.tc-2457000.))*1440.;q=f[valid].astype(float);r=s[valid].astype(float)
        p=1.e6*(q/np.median(q)-1.);sap=1.e6*(r/np.median(r)-1.)/max(.1,min(crowd,1.))
        b=block(x,p,sap,v.p0,v.s0,float(row['depth_ppm']),g.h0,0.,v.span)
        b.cycle=v.cycle;b.sec=v.sec;b.tc=v.tc;items.append(b)
    return row,items
def surface(blocks,width,ingress):
    # No S/N, selected shift, posterior shape, or strict flag from the first
    # screen is used to omit a low-information or unfavorable observed transit.
    grid=np.arange(-200.,200.01,2.);profiles=[]
    for b in blocks:
        x=b.x;X=np.column_stack([np.ones(len(x)),x,x*x])
        q=np.clip(.5+(.5*width-abs(grid[:,None]-x[None,:]*b.lim))/ingress,0.,1.)
        Z=q@X;Q=np.sum(q*q,axis=1)
        W=np.maximum(0.,Q-np.sum((Z@b.mp)*Z,axis=1));Wa=np.maximum(0.,Q-np.sum((Z[:,:2]@b.ma)*Z[:,:2],axis=1))
        u=lambda a:-(q@a-Z@(b.mp@(X.T@a)))
        ua=-(q@b.p-Z[:,:2]@(b.ma@(X[:,:2].T@b.p)))
        profiles.append(np.stack([u(b.p)/b.sp**2,W/b.sp**2,u(b.s)/b.ss**2,W/b.ss**2,ua/b.sp**2,Wa/b.sp**2],axis=1))
    return NS(grid=grid,table=np.stack(profiles,axis=1),width=width,ingress=ingress,n=np.array([b.cycle for b in blocks]),sec=np.array([b.sec for b in blocks]))
def curve(d,ch=0,mask=None):
    k=np.arange(len(d.n))if mask is None else np.flatnonzero(mask);tab=d.table[:,k,ch:ch+2]
    coef=CubicSpline(d.grid,tab,axis=0).c;ii=np.arange(len(k));n=d.n[k]
    def evaluate(dt):
        v=(np.clip(dt,-199.999,199.999)+200.)*.5;j=v.astype(int);x=2.*(v-j)[:,None]
        a,b,c,r=coef[:,j,ii,:]
        val=((a*x+b)*x+c)*x+r;grad=(3*a*x+2*b)*x+c
        u,w=np.sum(val,axis=0);dep=u/max(w,1.e-20)
        return dep*u,dep,2.*dep*grad[:,0]-dep*dep*grad[:,1],val
    return NS(eval=evaluate,n=n,sec=d.sec[k],grid=d.grid,table=tab,channel=ch)
def offsets(par,n):
    A,B=par[:2];k=n/60.
    if len(par)==2:return A+B*k,np.array([np.ones(len(k)),k])
    u,v,w=par[2:];arg=w*n/120.*2.*math.pi;s=np.sin(arg);c=np.cos(arg)
    return A+B*k+u*s+v*c,np.array([np.ones(len(k)),k,s,c,(u*c-v*s)*n/120.*2.*math.pi])
def estimate(curve,init,frequency_range=None):
    n=curve.n
    def obj(x):
        shift,D=offsets(x,n);g,dep,grad,val=curve.eval(shift)
        danger=shift-np.clip(shift,-188.,188.)
        return -.5*g+.05*(danger@danger),-.5*D@grad+.10*D@danger
    bounds=[(-138.,138.),(-168.,168.)]
    if len(init)>2:
        bounds+=[(-135.,135.),(-135.,135.),frequency_range or(max(.21,init[-1]-.58),min(59.99,init[-1]+.58))]
    res=minimize(obj,np.array(init),jac=True,method='L-BFGS-B',bounds=bounds,options={'ftol':1.e-13,'maxiter':300,'gtol':1.e-7,'maxls':60})
    shift,D=offsets(res.x,n);g,dep,grad,val=curve.eval(shift)
    return NS(x=res.x,score=g,dep=dep,valid=int(res.success and max(abs(shift))<195.),shift=shift,per=2.*dep*val[:,0]-dep*dep*val[:,1])
def seeds(rows):
    b=prepare(rows);n=b['n'];out=[]
    for m in read(V/'alternates.csv'):
        if m['id']!=ID:continue
        f=float(m['freq']);a=2.*math.pi*f*n
        M=np.column_stack([np.ones(len(n)),n/60.,np.sin(a),np.cos(a)])
        start=np.linalg.lstsq(M/b['s'][:,None],b['y']/b['s'],rcond=None)[0]
        out.append(np.r_[start,f*120.])
    return out
def go():
    row,blocks=get_inputs();print('direct transit windows',len(blocks),flush=True)
    times=[x for x in gzrows(V/'events.csv.gz')if x['id']==ID and int(x['strict'])]
    ks={int(q['cycle'])for q in times};s0=seeds(times)
    records=[];terms=[]
    for width,ingress in [(182.,31.),(169.,24.),(182.,15.),(200.,15.),(205.,30.),(213.,42.),(170.,44.),(182.,48.),(188.,72.),(196.,65.)]:
        d=surface(blocks,width,ingress)
        for mode,ch,mask in [('PDC',0,None),('SAP',2,None),('affine',4,None),('strict',0,np.isin(d.n,list(ks)))]:
            b=curve(d,ch,mask)
            nulls=[estimate(b,p)for p in [[0.,0.],[12.,30.],[-10.,-30.]]]
            null=max(nulls,key=lambda z:z.score)
            for k,p in enumerate(s0):
                v=estimate(b,p)
                if v.dep<0:continue
                T0,T1,A,B,F=v.x
                item=dict(mode=mode,branch=k,width=width,ingress=ingress,n=len(b.n),zero=null.score,peak=v.score,gain=v.score-null.score,depth=v.dep,offset=T0,slope=T1,A=A,B=B,
                        amp=np.hypot(A,B),freq=F/120.,ttv_period=float(row['period'])*120./F,valid=v.valid)
                records.append(item)
                if k<2 and width==182. and ingress==31.:
                   for i,n in enumerate(b.n):
                       terms.append(dict(mode=mode,branch=k,cycle=n,sec=b.sec[i],linear=null.shift[i],ttv=v.shift[i],gain=v.per[i]-null.per[i]))
    write(V/'joint.csv',records);write(V/'joint_term.csv',terms)
    for mode in ['PDC','SAP','affine','strict']:
        g=[r for r in records if r['mode']==mode and r['valid']]
        table=[max([r for r in g if r['branch']==k],key=lambda v:v['peak'])for k in range(8) if any(r['branch']==k for r in g)]
        print(mode,[(r['branch'],round(r['peak']-max(a['zero']for a in g),1),round(r['ttv_period'],1),round(float(r['amp']),1),r['width'],r['ingress'])for r in sorted(table,key=lambda v:-v['peak'])[:4]])
if __name__=='__main__':go()
