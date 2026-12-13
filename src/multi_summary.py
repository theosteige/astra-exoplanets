"""Unconditional shape fits, conditional stellar interpretation and convergence."""
from multi_ext_lock import *
from astropy.constants import R_earth,R_sun,au
from astropy.time import Time
RR=(R_sun/R_earth).value
def physical(t,name='main',mult=1.,seed=171431):
    h=star(t);z=readdraw(t,name).copy()
    z['period']*=mult
    rng=np.random.default_rng(seed+t)
    d=z.days;p=z.period
    z['ars']=np.sqrt(z.b**2+((1.+z.k)**2-z.b**2)/np.sin(np.pi*d/p)**2)
    z['rho']=(z.ars/4.20832)**3/p**2
    z['M']=rng.normal(h.M,h.em,len(z))
    z['R']=rng.normal(h.R,h.er,len(z))
    z['rho_star']=z.M/z.R**3
    z['rp']=z.R*RR*z.k
    z['v_ratio']=np.cbrt(z.rho/z.rho_star)
    z['e_min']=abs(z.v_ratio**2-1.)/(1.+z.v_ratio**2)
    z['a']=np.cbrt(z.M*(p/365.2569)**2)
    z['incident']=z.R**2*(h.teff/5772.)**4/z.a**2
    z['teq']=h.teff*np.sqrt(z.R*(R_sun/au).value/2./z.a)
    z['grazing']=z.b>1.-z.k
    z['t_pivot']=z.epoch+z.period*int(round((3400.-z.epoch.median())/p.median()))
    if 'lnamp'in z:z['amp']=np.exp(z.lnamp);z['rho_days']=np.exp(z.lnrho)
    return z
def summary(t):
    h=star(t)
    detail=[];short=[]
    names=sorted({p.stem.split('_',1)[1].rsplit('_',1)[0]for p in F.glob(str(t)+'_*.parquet')})
    for name in names:
        for m in ([1.,1.5,3.]if t==A and name=='main'else[1.]):
            z=physical(t,name,m)
            meta=dict(tic=t,name=name,mult=m,ndraw=len(z),runs=z.ensemble.nunique(),grazing=z.grazing.mean())
            kv=[]
            for k in z.columns:
                if k in ['i','walker','ensemble','grazing']:continue
                med,minus,plus,lo,hi=values(z[k])
                rr=rhat(z[k].to_numpy().reshape(meta['runs']*2,-1))if meta['runs']>=3 else np.nan
                kv.append(dict(**meta,key=k,med=med,minus=minus,plus=plus,lo=lo,hi=hi,rhat=rr))
            a=pd.DataFrame(kv);top=dict(meta,**dict(zip(a.key,a.med)))
            top['rhat']=a.rhat.max()
            short.append(top);detail.extend(kv)
    return short,detail
def run(ts=[A,B,J,G]):
    check();r=[];d=[]
    for t in ts:
        a,b=summary(t);r+=a;d+=b
    q=pd.DataFrame(r);q.to_csv(U/'fit_summary.csv',index=False)
    g=pd.DataFrame(d);g.to_csv(U/'fit_detail.csv',index=False)
    print(q[q.name=='main']['tic mult epoch period rp k b depth hours rho rho_star v_ratio a incident rhat'.split()].round(6).to_string(index=False))
    print(q[(q.mult==1)].groupby('tic')[['period','depth','hours','rp']].agg(['min','max']).round(6).to_string())
    return q,g
if __name__=='__main__':run()
