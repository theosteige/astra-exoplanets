"""Post hoc injection sensitivity of the discovery screen. No holdout access."""
from qr_scan import *
def run():
    records=[];cut=[];scores=read(Q/'nulls.csv')
    for r,x,_ in registered(ALLOC):
        a=load(r,x);m=residual(a);f=period_grid(a.r,a);peak=response(a,m,f)
        C,S,_,_,_=basis(m,f);B=m.Q;z=m.res;df=8191;hist=[]
        rng=np.random.default_rng(298732+int(a.v[1:]))
        def stat(y):
            y-=y@B@B.T
            gain=((y@C)**2+(y@S)**2)/np.maximum(np.sum(y*y,axis=1)[:,None],1.e-20)
            return gain.max(axis=1),gain.argmax(axis=1)
        for name in ['white_conditional','night_wild','week_wild']:
            g=a.n if name=='night_wild'else np.array([np.floor((a.t[a.n==n].mean()-a.t0)/7.)for n in a.n])
            _,ix=np.unique(g,return_inverse=True);n=int(ix.max()+1);mx=[]
            for start in range(0,df,256):
                size=min(256,df-start)
                if name=='white_conditional':y=rng.normal(size=(size,len(z)))
                else:y=(rng.integers(0,2,(size,n))*2.-1.)[:,ix]*z
                mx.extend(stat(y)[0])
            q=np.array(mx);hist.append(q)
            prior=next(v for v in scores if v['id']==a.v and v['reference']==name)
            assert int(prior['hits'])==int(sum(q>=peak['fraction']-1.e-12))
            # Sorted threshold requires <=26 hits in 8,191. (26+1)*3/8192 < 0.01.
            cut.append(dict(id=a.v,reference=name,critical_fraction=np.sort(q)[-27]))
        bound=max(c['critical_fraction']for c in cut if c['id']==a.v)
        for mass in [1,3,5,10]:
            rng=np.random.default_rng(887090+int(a.v[1:]))
            total=2048;count=0;found=0;right=0
            for _ in range(total//128):
                p=np.exp(rng.uniform(np.log(num(a.r['pin'])),np.log(num(a.r['pout'])),128))
                amp=K(mass,p,num(a.r['mass']));phase=rng.uniform(0,2.*np.pi,128)
                wave=amp[:,None]*np.cos(2.*np.pi*m.t[None,:]/p[:,None]-phase[:,None])
                white=solve_triangular(m.L,wave.T,lower=True,check_finite=False).T
                y=rng.normal(size=white.shape)+white
                frac,j=stat(y);correct=(abs(f[j]-1./p)*m.span<=.5)
                passnull=frac>bound+1.e-12
                found+=int(sum(passnull&correct));count+=int(sum(passnull));right+=int(sum(correct))
            records.append(dict(id=a.v,mass=mass,trials=total,above_threshold=count,nearest_peak=right,found=found,fraction=found/total))
        print(a.v,'conditional power',*[round(q['fraction'],3)for q in records[-4:]],flush=True)
    write(Q/'power.csv',records);write(Q/'critical.csv',cut)
if __name__=='__main__':run()
