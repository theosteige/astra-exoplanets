"""A folded diagnostic for TRICERATOPS based exclusively on the three original passages."""
from toi2493_fit import *
from toi2493_catalog import V
import batman
def curves():
    for band in ['562','832']:
        p=next(loc.glob('*'+band+'_sensitivity.dat'))
        data=np.array([[float(x) for x in s.split()] for s in p.read_text().splitlines() if len(s.split())==2 and not s.startswith('#')])
        data=data[data[:,0].argsort()]
        data[:,1]=np.maximum(0,np.minimum.accumulate(data[::-1,1])[::-1])
        print(band,len(data),np.interp([.05,.1,.2,.5,1.],data[:,0],data[:,1]))
        np.savetxt(V/f'g{band}.csv',data,delimiter=',',fmt='%.7f')
def make(label='train3',nb=12,degree=1,branch='train',seed=311380):
    fn=V/f'fit_{label}.json'
    if fn.exists():return
    # One draw near the mode in phase, shape and depth. Avoid taking medians
    # of strongly correlated velocity, density and eccentricity parameters.
    file=next(FITS.glob(branch+f'_{seed}_*.parquet'))
    a=pd.read_parquet(file)
    p=softmax(a.logwt.to_numpy())
    x=a[['T','period','dur','b','k','u','v']].to_numpy()
    med=np.array([np.interp(.50,np.cumsum(p[j]),r[j]) for r in x.T for j in [np.argsort(r)]])
    scale=np.sqrt(p@((x-med)**2))
    i=np.argmin(np.sum(((x-med)/scale)**2,axis=1))
    row=a.iloc[i]
    model=Fit(branch,ns=7)
    w=model.w
    v=w.curve(row['T'],row.period,row.k,row.b,row.aR,row.e,row.om,row.u,row.v)
    tr=w.o.y-v
    n=0;obs=[]
    for s in w.o.s:
        sl=slice(n,n+s.n);n+=s.n
        x=s.t-row['T']-row.period*s.cy
        X=np.vander(s.x,degree+1,increasing=True)
        A=X/np.sqrt(s.s2[:,None])
        baseline=X@np.linalg.lstsq(A,v[sl]/np.sqrt(s.s2),rcond=None)[0]
        obs.append(pd.DataFrame(dict(sec=s.sec,t=s.t,dt=x,flux=s.y-baseline,tr=tr[sl],err=np.sqrt(s.s2))))
    z=pd.concat(obs).sort_values('dt').reset_index(drop=True)
    z.to_csv(V/f'phot_{label}.csv',index=False)
    sub=z[abs(z.dt)<.29].reset_index(drop=True)
    d=sub.groupby(sub.index//nb).agg(t=('dt','mean'),flux=('flux','mean'),sigma=('err',lambda x:np.sqrt((x**2).sum())/len(x)),width=('dt',lambda x:np.ptp(x)),model=('tr','mean'),n=('tr','size'))
    d=d[d.n==nb]
    d['flux']=1.+d.flux*1e-6
    e1=np.std((z.flux-z.tr)[abs(z.dt)>.16],ddof=1)/np.sqrt(nb)
    e2=np.std((d.flux-1)*1e6-d.model,ddof=1)
    e3=np.median(d.sigma)
    use=max(e1,e2,e3)
    d.to_csv(V/f'fold_{label}.csv',index=False)
    m=dict(sectors=[s.sec for s in w.o.s],depth=-tr.min(),exptime=np.median(d.width)+1./720.,period=row.period,epoch=row['T'],nbin=len(d),nfull=len(sub),noise1=e1,noise2=e2,noise3=e3,use=use,source=str(file),template_index=int(i),degree=degree,duration=row.dur)
    fn.write_text(json.dumps(m,indent=1));print(label,m)
if __name__=='__main__':
    curves()
    make()
    make('trainq',12,2)
    make('train9',9)
    make('train18',18)
