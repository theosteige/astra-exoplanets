"""Known clocks, both signs, giant and phase checks, and periodogram algebra tests."""
from co_search import *
from scipy.optimize import least_squares
def piprobes(s):
    q0,g0,basis0=men(s);t=s.t;h=-np.sin(2*np.pi*(t-2458325.5041)/6.267823)
    out=[]
    for mode in ('main','simple','annual','red'):
        for orbit in ('free','constrained'):
            X=design(s,CLOCKS[s.id],mode)
            if orbit=='free':q,g,basis=q0,g0,basis0
            else:
                Xw=X/s.err[:,None];Q=np.linalg.svd(Xw,full_matrices=False)[0]
                prior=np.array([2088.8,0.,.642,np.radians(-30.1),192.4])
                spread=np.array([.4,1.0,.004,np.radians(.5),1.5])
                def err(theta):
                    q=prior+spread*theta
                    a=(s.y-giant(t,q))/s.err
                    return np.r_[a-Q@(Q.T@a),theta]
                sol=least_squares(err,np.zeros(5),max_nfev=80);q=prior+spread*sol.x
                g=giant(t,q);basis=basis0
            a=build(s,np.c_[design(s,CLOCKS[s.id],mode,exc=0),basis],s.y-g,mode=='red')
            r=point(a,CLOCKS[s.id][0]);v,e,z=signed(a,h);vs,es,zs=signed(a,-h)
            assert abs(vs+v)<1.e-10 and abs(z+zs)<1.e-10
            other=build(s,np.c_[design(s,CLOCKS[s.id],mode,exc=1),basis],s.y-g,mode=='red')
            rr=point(other,CLOCKS[s.id][1])
            out.append(dict(label=s.label,pipe=s.pipe,mode=mode,orbit=orbit,giantP=q[0],tp=2458388.6+q[1],ecc=q[2],omega=np.degrees(q[3]),K_giant=q[4],rms=a.scale,
                            signed_A=v,err=e,z=z,negative=zs,pass3=int(z>=3.),d_A=rr['A'],d_Z=rr['raw_z'],**r))
    return out
def run():
    rows=getdata();knownrows=[];parts=[];pimen=[];check=[]
    for s in scientific(rows):
        key=s.label
        p=minimize_clocks(s);a,P=fixed(s,p);z=grid(a,P)
        for u in [0,int(z.gain.argmax()),len(P)//2,len(P)-1]:
            h=np.c_[design(s,p),signal(s.t,P[u])]
            Xw=whiten(a.L,h);yw=whiten(a.L,s.y)
            fitjoint=np.linalg.lstsq(Xw,yw,rcond=None)[0]
            gain=a.rss-np.linalg.norm(yw-Xw@fitjoint)**2
            mismatch=abs(gain-z.gain[u]);db=max(abs(fitjoint[-2:]-[z.bc[u],z.bs[u]]))
            if mismatch>1.e-8 or db>1.e-8:raise ValueError('GLS identity')
            check.append(dict(series=key,period=P[u],score_error=mismatch,coef_error=db))
        for j,prior in enumerate(CLOCKS[s.id]):
            parts+=split(s,prior,exc=j,kind='prior')
            for mode in ('main','simple','red','DRS','annual'):
                t=series(rows,s.id,mode,s.join)if mode=='DRS' else s
                a=fit(t,CLOCKS[t.id],mode,exc=j)
                priorfit=point(a,prior)
                r=point(fit(t,p,mode,exc=j),p[j])
                knownrows.append(dict(label=key,model=mode,prior=prior,published_A=priorfit['A'],published_Z=priorfit['raw_z'],published_pass=int(priorfit['raw_z']>=3.),**r))
    for pipe in ('primary','DRS','lenient','native','flat'):
        s=series(rows,'c04',pipe);pimen.extend(piprobes(s))
    write(C/'controls.csv',knownrows);write(C/'signed.csv',parts);write(C/'pimen.csv',pimen);write(C/'algebra.csv',check)
    for v in knownrows:
        if v['model']=='main':print(v['label'],v['prior'],v['published_Z'],v['P'],v['raw_z'])
    for v in pimen:
        if v['pipe']=='primary'and v['mode']in ('main','red'):print(v['orbit'],v['mode'],v['giantP'],v['signed_A'],v['z'],v['d_Z'])
if __name__=='__main__':run()
