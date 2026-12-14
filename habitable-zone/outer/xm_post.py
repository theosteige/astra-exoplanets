"""Exploratory follow-through with the same discovery inputs only. No gate changes."""
from xm_scan import *
from xm_package import DISC
SECOND='9082e65f3d3f52a6da11c4e3b896d4b2f6da76e48ace52b9dbee6a030730a132'
def audit(obs):
    data,_=samples(obs);out=defaultdict(list)
    ctrl=read(OUT/'summary.csv')
    if any(int(z['trigger'])for z in ctrl):raise ValueError('no post hoc follow-up on triggers')
    for k in LIVE:
        S=data[k,'primary'];theta=giant(S[0])if k==G35 else None
        trial=next(x for x in read(OUT/'peaks.csv')if x['host']==k)
        best={q:num(u)for q,u in trial.items()if q!='host'}
        for pipe in ['primary']+(['alternate']if k!=L31 else[]):
            arms=data[k,pipe];th=giant(arms[0])if k==G35 else theta
            for arm in arms:
                m=model(arm,th);control=signed([model(arm,th,controller=True)],lambda t:signature(k,t))
                med=np.median(arm.t)
                for era,sel in [('all',arm.t>0),('first',arm.t<med),('last',arm.t>=med)]:
                    z=model(chop(arm,sel),th)
                    out['epochs'].append(dict(host=k,arm=arm.name,pipe=pipe,era=era,n=len(z.t),controlK=control['signedK'],controlZ=control['z'],**phase([z],best)))
        for mass in [3.,5.,10.]:
            results=defaultdict(list)
            for p in np.geomspace(*PB[k],8)[1:-1]:
                amp=K(mass,p,MSTAR[k])
                for ph in np.pi*np.arange(4)/4:
                    for sign in [1,-1]:
                        def fn(t):return sign*np.sin(2*np.pi*(t-EPOCH)/p+ph)
                        altered=[]
                        for s in S:
                            u=chop(s,s.t>0);u.y+=amp*fn(u.t);altered.append(u)
                        th=giant(altered[0])if k==G35 else None
                        m=models(altered,th);g=search(m)
                        pt=g.p[g.Q.argmax()];z=signed(m,fn)['z']
                        recovery=bool(abs(1./pt-1./p)*np.ptp(g.t)<.5 and np.max(g.Q)>=6. and z>0.)
                        results[sign].append((z,np.max(g.Q),int(recovery)))
            for sign,v in results.items():
                a=np.asarray(v)
                out['refitted'].append(dict(host=k,mass=mass,sign=sign,n=len(v),median_z=np.median(a[:,0]),median_max=np.median(a[:,1]),recovered=int(np.sum(a[:,2])),fraction=np.mean(a[:,2])))
    return out
if __name__=='__main__':
    output=audit(opened(DISC,SECOND))
    dest=XM/'diagnostics';dest.mkdir(exist_ok=True)
    for name,rows in output.items():
        p=dest/(name+'.csv')
        if p.exists():raise ValueError('previous output')
        write(p,rows)
    print('PASS',[(f,len(u))for f,u in output.items()])
