"""Illustrative timing scales for the previously reported TOI-1812.02 variation.
The two known other candidates are omitted on purpose. This is a direct-effect
scale comparison, never a many-body exclusion or a stability argument.
"""
from gi_fit import *
import tx_pair
tx_pair.X=G
def values():
    row=next(q for q in read(G/'stars.csv')if q['tic']=='207425167')
    inner=next(q for q in read(G/'clocks.csv')if q['id']=='GI012')
    wide=[r for r in gzrows(G/'wide/events.csv.gz')if r['id']=='GI012'and r['strict']=='1']
    n,y,s=np.array([[float(r[k])for k in ['cycle','dt','err']]for r in wide]).T
    wt=1./np.sqrt(s**2+4.);A=np.array([np.ones(len(n)),n]).T
    proj=A@np.linalg.pinv(wt[:,None]*A)@np.diag(wt)
    def resid(y):return y-proj@y
    return float(row['mass']),float(row['pin']),float(row['pout']),float(inner['period']),n.astype('i'),y,wt,resid
def assess(p,steps,routine,data):
    M,pin,pout,p1,n,y,w,fun=data
    m,q,s,x,y0,h,k,lam=p
    N=76;rel=np.zeros(2*N+1);b=np.zeros_like(rel)+np.nan;d=np.zeros(2)
    flag=routine(m/(332946.*M),q/(332946.*M),s/p1,x,y0,h,k,lam,N,steps,rel,b,d)
    if flag:raise ValueError(str(flag))
    off=rel[n-74+N]*p1*1440.
    r=fun(off)
    return dict(m_inner=m,m_outer=q,p2=s,e1x=x,e1y=y0,e2x=h,e2y=k,phase=lam,min_sep_a1=d[0],raw_range_min=np.ptp(off),range_min=np.ptp(r),rms_min=np.std(r),chi=sum((w*fun(y-off))**2))
def run():
    rng=np.random.default_rng(18122026);data=values();M,pin,pout,p,n,y,w,fun=data
    print('measured',len(y),np.ptp(fun(y)),np.std(fun(y)),sum((w*fun(y))**2),flush=True)
    routine=tx_pair.library();r=[]
    for j in range(900):
        m1=rng.choice([4.,12.,30.]);m2=10.
        p2=rng.choice([pin,pout,rng.uniform(pin,pout),rng.uniform(pin,pout)])
        e1=rng.uniform(0.,.35);e2=rng.uniform(0.,.60)
        w1,w2,phi=rng.uniform(-np.pi,np.pi,3)
        args=(m1,m2,p2,e1*np.cos(w1),e1*np.sin(w1),e2*np.cos(w2),e2*np.sin(w2),phi)
        v=assess(args,52,routine,data);v['check_sec']='';r.append(v)
    r.sort(key=lambda d:-d['range_min'])
    for d in r[:12]:
        a=[d[k]for k in 'm_inner m_outer p2 e1x e1y e2x e2y phase'.split()]
        z=assess(a,128,routine,data);d['check_sec']=abs(z['range_min']-d['range_min'])*60.
    print('models',len(r),'peak',r[0]['range_min'],'chi_min',min(z['chi']for z in r),'max_numerical_s',max(float(z['check_sec'])for z in r[:12]),flush=True)
    write(G/'scales.csv.gz',r)
if __name__=='__main__':run()
