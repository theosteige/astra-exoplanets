"""Check sensitivity to the TP inclination and phase convention.

Pair the same sampled radii, eccentricities and arguments as the earlier run.
Generate cos(i) from the actual PyTransit conjunction and compare to native.
All evidence printed here comes from the existing light curves.
"""
import epic211_alternating as al
import numpy as np,pandas as pd,sys
from scipy.stats import qmc
from scipy.special import logsumexp,betaincinv
def trial(b,flat,seed,power):
    n=2**power
    b.stellar(al.M,al.R,3500.)
    b.setup()
    a=al.semi(al.M,al.R,b.per)
    u=qmc.Sobol(4,scramble=True,seed=seed).random_base2(power)
    z=[]
    for j in range(0,n,2048):
        x=u[j:j+2048]
        v,jac=al.mixture(x[:,0],.8,.09)if flat else(x[:,0].copy(),np.ones(len(x)))
        rp=al.ml.sample_rp(v,np.full(len(x),al.M),flat)
        k=rp*al.L.Rearth/(al.R*al.L.Rsun)
        e=betaincinv(.867,3.03,x[:,1]);w=x[:,2]*2*np.pi
        ca=(1+k)*(1+e*np.sin(w))/(a*(1-e**2))
        ci=ca*x[:,3]
        good=(a*(1-e)>=1+k)&(ci<1.)
        # Filter collisions before taking arccos, including on rejected rows.
        y=b.model(b.per,k[good],np.zeros(good.sum()),np.full(good.sum(),a),ci[good],e[good],w[good])
        out=b.logL(y)+np.log(jac[good]*ca[good])[:,None]
        assert np.isfinite(out).all()
        z.append(out)
    lw=np.vstack(z)
    s=logsumexp(lw,axis=0);ess=np.exp(2*s-logsumexp(2*lw,axis=0))
    for i,name in enumerate(b.names):
        if flat==b.flat[i]:
            yield {'group':b.group,'case':name,'seed':seed,'N':n,'lnZ_consistent':s[i]-np.log(n),'ess':ess[i]}
def run():
    rows=[]
    for group in ('main','pixels'):
        b=al.Bank(group)
        for f in (False,True):
            nm='tpflat'if f else'tp'
            ref=pd.read_csv(al.D/f'{group}_{nm}_16_5728.csv')
            for seed in range(5728,5736):
                for r in trial(b,f,seed,16):
                    mask=(ref['case']==r['case'])&(ref.seed==seed)
                    r['lnZ_native']=ref[mask].lnZ.item()
                    rows.append(r)
                print(group,nm,seed,flush=True)
    df=pd.DataFrame(rows)
    assert not df.duplicated(['case','seed']).any()
    df.to_csv(al.D/'tp_convention.csv',index=False)
    res=[]
    for name,a in df.groupby('case'):
        x=a.lnZ_consistent.to_numpy();y=a.lnZ_native.to_numpy()
        assert len(x)==8
        loo=[np.exp(logsumexp(np.delete(x,j))-logsumexp(np.delete(y,j)))for j in range(8)]
        res.append(dict(case=name,ratio=np.exp(logsumexp(x)-logsumexp(y)),jk_se=np.std(loo)*np.sqrt(7)))
    out=pd.DataFrame(res)
    print(out.round(5))
    out.to_csv(al.D/'tp_summary.csv',index=False)
if __name__=='__main__':run()
