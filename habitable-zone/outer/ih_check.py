"""Synthetic code test (no network), deterministic signed fixed-period photometric injections."""
from ih_scan import *
def phase(f,vs,p,c,h):
    lo,hi=vs[0]['t'][0],vs[-1]['t'][-1];period=f['period']
    if abs(period/p-1)*(hi-lo)>1.3*h:return False
    return bool(abs((f['t0']-c+.5*p)%p-.5*p)<.55*h)
def synthetic():
    rng=np.random.default_rng(138443);visits=[]
    pars=(.219,.22,12.,28.);r,m,_,_=pars
    p,c,h=14.3719,3.411,1.38/24.
    d=(1.6/r/RATIO)**2
    for j,k in enumerate((1,6,9)):
        t=np.arange(.44,26.8,1./720.)+27.31*k
        phase0=t-27.31*k
        q=((phase0>12.65)&(phase0<14.17)).astype(int)
        y=rng.normal(0,.0045,t.size)+.0012*np.sin(2*t)-d*ev.integrated(((t-c+p/2)%p-p/2)/h,1./720./h)
        A={u:rng.normal(0.,.005,len(t))for u in TERMS}
        A.update(TIME=t,QUALITY=q,PDCSAP_FLUX=1.+y,SAP_FLUX=1.+y+rng.normal(0,.0015,t.size))
        visits.append(setup(dict(sector=k),A))
    b,v,e=study(visits,pars,forced=[h])
    inverse=[prepare(dict(g,pdc=-g['pdc'],sap=-g['sap']))for g in visits]
    a,u,_=study(inverse,pars,forced=[h])
    mirror=len(a)==len(b)and all(x['sign']==-y['sign']and x['period']==y['period']and abs(x['joint_z']-y['joint_z'])<1.e-10 for x,y in zip(a,b))
    if not mirror or not phase(b[0],visits,p,c,h)or b[0]['bank_fail']or b[0]['local_fail']:raise ValueError('signed synthetic '+str(b[0]))
    return dict(mirror=mirror,p=p,c=c,h=h,radius=1.6,top=b[0],volume=v)
def diagnostics(vs,pars,tic):
    r,m,lo,hi=pars
    power=[]
    for phase0 in (.127,.418,.639,.872):
        p=lo*(hi/lo)**phase0
        # Support-maximized phase is fixed using finite timestamps only. No flux-dependent selection.
        h=.82*hours(r,m,p)/24.;tau=vs[0]['t'][0]+p*(np.arange(61)+.5)/61.
        counts=np.zeros(len(tau),int)
        for v in vs:
            t=v['t'];i=np.ceil((t[0]-tau)/p)
            for j in range(1+math.ceil(np.ptp(t)/p)):
                c=tau+(i+j)*p
                n=np.searchsorted(t,c+.5*h)-np.searchsorted(t,c-.5*h)
                counts+=(n*ls.TICK>.83*h)&(c>t[0]+1.4*h)&(c<t[-1]-1.4*h)
        c=float(tau[np.argmax(counts)])
        for radius in (1.,1.6,2.35):
            delta=(radius/r/RATIO)**2
            for s in (1,-1):
                inj=[]
                for v in vs:
                    u=((v['t']-c+.5*p)%p-.5*p)/h
                    y=s*delta*ev.integrated(u,v['dt']/h)
                    inj.append(dict(v,pdc=v['pdc']-y,sap=v['sap']-y))
                z,_=refit(inj,p,c,h,s,r)
                power.append(dict(tic=tic,sign=s,period=p,t0=c,hours=h*24.,predicted=int(max(counts)),injected=radius,**z))
    return power
if __name__=='__main__':print(json.dumps(synthetic())[:1050])
