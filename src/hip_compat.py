"""Competing RV models near 122 d and 26 d. Deterministic multi-start profiles.
A high eccentricity alternative is allowed even if it approaches existing orbits.
"""
from hip_rv import *
from scipy.optimize import differential_evolution
from functools import partial
def basis(t,p,e,phase):
    # t relative to time origin; negative phase is negative M at t=0.
    M=((t/p+phase+.5)%1.-.5)*2.*np.pi
    E=M+.85*e*np.sign(np.sin(M))
    for _ in range(8 if e>.75 else 5):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    c=np.cos(E)
    return (c-e)/(1.-e*c)+e,-np.sqrt(1.-e*e)*np.sin(E)/(1.-e*c)
class Profile:
    def __init__(self,a,lab,periods,ecc,seed,model):
        self.x,self.n=build(a,lab)
        self.t=a.t.values-2200.
        self.y=a.y.values
        self.v=a.err.values**2
        self.ids,self.i=np.unique(a.inst.to_numpy(),return_inverse=True)
        self.lab=lab;self.bounds=periods;self.ecc=ecc;self.model=model
        self.seed=seed
    def ll(self,z,full=False):
        p,e,ph=z[:3];lj=z[3:]
        X=np.column_stack((self.x,*basis(self.t,p,e,ph)))
        v=self.v+np.exp(2.*lj[self.i])
        A=X.T/v
        H=A@X
        par=np.linalg.solve(H,A@self.y)
        r=self.y-X@par
        l=-.5*(np.dot(r,r/v)+np.log(2.*np.pi*v).sum())
        if not full:return -l
        b,c=par[-2:];k=np.hypot(b,c);w=np.arctan2(c,b)
        tc_nu=.5*np.pi-w
        E0=2.*np.arctan2(np.sqrt(1.-e)*np.sin(tc_nu*.5),np.sqrt(1.+e)*np.cos(tc_nu*.5))
        t0=2200.+p*((E0-e*np.sin(E0))/(2.*np.pi)-ph)
        assert np.max(abs(k*rvwave(self.t+2200.,p,t0,e,w)-X[:,-2:]@par[-2:]))<1.e-6
        nt=len(par)+len(self.ids)+int(self.bounds[0]!=self.bounds[1])+2*int(self.ecc>0.)
        row=dict(model=self.model,lab=self.lab,P=p,e=e,K=k,w=w,t0=t0,logL=l,BIC=nt*np.log(len(r))-2.*l,n=len(r),nparam=nt,phase=ph,rms=np.mean(r*r)**.5)
        row.update(dict(zip(self.n,par[:-2])))
        row.update({'e_'+k:v for k,v in zip(self.n,np.sqrt(np.diag(np.linalg.inv(H)))[:-2])})
        row.update({'jit_'+k:v for k,v in zip(self.ids,np.exp(lj))})
        return row
    def run(self):
        # Free amplitudes for both quadratures. Circular solutions have no independent M0.
        limits=[self.bounds,(0.,self.ecc),(-.5,.5) if self.ecc else (0.,0.)]+[(-3.5,2.3)]*len(self.ids)
        ans=[]
        for j in range(3 if self.ecc>.6 else 2):
            res=differential_evolution(self.ll,limits,tol=2.e-9,popsize=11,maxiter=240,polish=True,rng=np.random.default_rng(self.seed+j))
            ans.append(-res.fun)
            if -res.fun>=max(ans):best=res.x
        row=self.ll(best,full=True)
        row.update(spread=max(ans)-min(ans),seed=self.seed)
        return row
def main():
    a=data();rows=[]
    versions=[('122ecc',(113.,132.),.88),('122moderate',(113.,132.),.4),('122circ',(113.,132.),0.),('3Lecc',(3.*FR['L'][0],3.*FR['L'][0]),.88),('26circ',(24.,28.),0.),('26ecc',(24.,28.),.5)]
    for dataid,b in [('joint',a),('keck',a[a.inst=='HIRES'])]:
        for base in ['bc','bcs']:
            for m,p,e in versions:
                i=len(rows)
                q=[Profile(b,label,p,e,827005+37*(i+j),m).run() for j,label in enumerate([base,base+'L'])]
                for j,x in enumerate(q):
                    u=fit(b,x['lab'])[0]
                    x.update(sample=dataid,base=base,extra=j,dBIC_alternative=u['BIC']-x['BIC'],dLL_alternative=x['logL']-u['ll'],dBIC_L=q[0]['BIC']-q[1]['BIC'],dLL_L=q[1]['logL']-q[0]['logL'])
                    rows.append(x)
                z=q[1]
                print(dataid,base,m,'alt p/e/K',np.round([q[0]['P'],q[0]['e'],q[0]['K']],3),'with L',np.round([z['P'],z['e'],z['K'],z['L'],z['e_L'],z['dLL_L'],z['dBIC_L']],3),'spread',round(max(v['spread'] for v in q),4),flush=True)
                pd.DataFrame(rows).to_csv(OUT/'rv_competing.csv',index=False)
if __name__=='__main__':main()
