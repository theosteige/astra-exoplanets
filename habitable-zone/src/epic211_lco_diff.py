"""Differential photometry with held-out stars and whole-night block errors."""
import epic211_lco_flux as lf
from epic211_lco_plan import *
from scipy.stats import t as student
import warnings
HOST=int(GID)
def load():
    return pd.read_csv(EXT/'train_counts.csv.gz',dtype={'sid':np.int64})
def framecut(data,reason):
    d=data.query("role=='fit' & mag<15.6 & sep>=15 & b20==0 & maxpix<80000").pivot(index='id',columns='sid',values='a20')
    if reason is None:
        base=d.median(axis=0).where(d.notna().sum(axis=0)>=24).dropna()
    else:base=reason
    z=d[[]].join(d.reindex(columns=base.index).div(base,axis=1))
    x=pd.DataFrame({'transparency':z.median(axis=1),'err':1.4826*z.sub(z.median(axis=1),axis=0).abs().median(axis=1),'nref':z.count(axis=1)})
    x=x.reindex(sorted(data.id.unique()))
    x['eligible']=(x.nref>=20)&(x.transparency>.8)&(x.err/x.transparency<.024)
    return x,base
def robust(x):
    u=np.asarray(x);return 1.4826*np.nanmedian(abs(u-np.nanmedian(u)))
def exptime(t):return t//1
def daynum(series):return np.floor(np.asarray(series)+.5).astype(int)
def design(z,model):
    x=(z.x.to_numpy()-2048.)/2048
    y=(z.y.to_numpy()-2048.)/2048
    c=z.c.to_numpy()-1.
    units=[np.ones(len(z))];std=[1e7]
    if 'P'in model:units.extend((x,y));std.extend([9e3,9e3])
    if 'Q'in model:units.extend((x*x-.3,x*y,y*y-.3));std.extend([4e3]*3)
    if 'C'in model:units.append(c);std.append(3500.)
    if 'c'in model:units.append(c);std.append(1000.)
    if 'w'in model:units.append(c);std.append(12000.)
    return np.array(units).T,np.array(std)
def reduced(data,ap):
    ap=str(ap)
    r=data.copy()
    r['f']=r['a'+ap]
    r['err']=1e6*r['n'+ap]/r.f.clip(lower=1)
    r['valid']=(r.f>0)&(r['b'+ap]==0)&(r.maxpix<80000)&(r.sky_n>450)&(r.dx.abs()<6)&(r.dy.abs()<6)&(r.width.between(4.,13.))
    r['night']=daynum(r.bkjd)
    return r
def learn(data,ap):
    h,ref=framecut(data,None)
    q=reduced(data[data.id.isin(h[h.eligible].index)],ap)
    fit=q[(q.role=='fit')&q.valid&(q.mag<17.2)&(q.sep>13.)&(q.err<22000)]
    m=fit.pivot(index='id',columns='sid',values='f')
    f0=m.median()
    l=1e6*np.log(m/f0)
    l=l.sub(l.median(axis=1),axis=0)
    sig=1.4826*(l-l.median()).abs().median()
    # Reference eligibility uses only off-event data and only the fit group.
    ix=f0.index[(m.notna().sum()>.70*len(m))&(sig<30000)]
    table=pd.DataFrame(dict(f0=f0,sig=sig)).loc[ix].copy()
    return h,ref,table
def solve(B,y,s,prior):
    q=1./s**2
    for _ in range(4):
        C=np.linalg.inv(B.T@(q[:,None]*B)+np.diag(prior**-2))
        beta=C@(B.T@(q*y))
        pull=(y-B@beta)/s
        q=np.minimum(1.,2./np.maximum(abs(pull),1.e-6))/s**2
    return beta,C,robust(pull)
def detrend(data,cal,ap,model,leave=True):
    h,ref,T=cal
    flag,_=framecut(data,ref)
    tab=reduced(data,ap)
    out=[]
    for n,z in tab.groupby('id',sort=True):
        if not flag.at[n,'eligible']:continue
        sub=z[z.valid].copy()
        if not len(sub):continue
        B,P=design(sub,model)
        look=T.reindex(sub.sid)
        use=look.f0.notna().to_numpy()&(sub.err.to_numpy()<22000)
        if use.sum()<20:continue
        y=1e6*np.log(sub.f.to_numpy()/look.f0.to_numpy())
        s=np.sqrt(sub.err.to_numpy()**2+np.clip(.65*look.sig.to_numpy(),2500.,15000.)**2+1100.**2)
        beta,cov,spread=solve(B[use],y[use],s[use],P)
        sub['nfit']=int(use.sum());sub['spread']=spread
        sub['res']=1e6*np.log(sub.f)-B@beta
        sub['calerr']=np.sqrt(np.sum((B@cov)*B,axis=1))
        sub['cterm']=B[:,-1]*beta[-1] if model.endswith(('C','c','w')) else 0.
        if leave:
            for j in np.flatnonzero(use):
                u=use.copy();u[j]=False
                beta,cov,_=solve(B[u],y[u],s[u],P)
                ii=sub.index[j]
                sub.at[ii,'res']=1e6*np.log(sub.f.iloc[j])-B[j]@beta
                sub.at[ii,'calerr']=np.sqrt(B[j]@cov@B[j])
        out.append(sub)
    if not out:return pd.DataFrame()
    return pd.concat(out,ignore_index=True)
def nights(diff):
    out=[]
    for (sid,b),d in diff.groupby(['sid','night'],sort=True):
        w=1/(d.err.to_numpy()**2+1200.**2)
        a=w/w.sum()
        R=d.res.to_numpy()
        y=np.sum(a*R)
        formal=np.sqrt(1/w.sum())
        sc=np.sqrt(np.sum(a*(R-y)**2)/max(1,len(a)-1))
        row=dict(sid=int(sid),night=int(b),mag=d.mag.iloc[0],col=d.c.iloc[0],sep=d.sep.iloc[0],role=d.role.iloc[0],
            x=d.x.mean(),y=d.y.mean(),N=len(d),bkjd=np.sum(a*d.bkjd),log=y,formal=formal,scatter=sc,
            calerr=np.sum(a*d.calerr),sp=d.spread.median(),air=d.air.mean(),nfit=d.nfit.median(),cterm=d.cterm.mean())
        out.append(row)
    return pd.DataFrame(out)
def contrast(frame,mode='time'):
    d=frame[frame.N>=2].sort_values(['sid','night']).copy()
    out=[]
    for sid,z in d.groupby('sid'):
        if len(z)<4:continue
        t=z.bkjd.to_numpy()
        y=z.log.to_numpy()
        err=z.formal.to_numpy()
        spread=z.scatter.to_numpy()
        wt=np.maximum(err,spread)**2+2500.**2
        for j in range(len(t)):
            dx=t-t[j]
            base=np.flatnonzero(dx!=0)
            if mode=='adj':
                if j==0 or j==len(t)-1:continue
                base=np.array([j-1,j+1])
                w=np.abs(dx[base])[::-1]
            elif mode=='global':w=1./wt[base]
            elif mode=='time':w=1./(wt[base]*(1.+(abs(dx[base])/2.5)**2))
            elif mode=='uniform':w=np.ones(len(base))
            else:raise ValueError(mode)
            w=w/np.sum(w)
            a=np.zeros(len(z));a[base]=w;a[j]=-1
            indep=np.sqrt(np.sum(a*a*err*err))
            actual=np.sqrt(np.sum(a*a*np.maximum(err,spread)**2))
            y0=y[j]-y
            out.append(dict(sid=int(sid),night=int(z.night.iloc[j]),depth=-y0@a,photon=indep,noise=actual,lever=np.linalg.norm(a),gap=np.sum(w*abs(dx[base]))))
    if not out:return pd.DataFrame()
    return pd.DataFrame(out).merge(d,on=['sid','night'],validate='one_to_one')
def scale(q):
    return q.depth.abs().median()*1.4826
def trial(data,ap,model):
    cal=learn(data,ap)
    dif=detrend(data,cal,ap,model)
    n=nights(dif)
    out=[]
    for mode in ['time','adj','global']:
        q=contrast(n,mode)
        z=q[(q.role=='fit')&(q.mag<=15.6)&(q.sep>14)]
        t=q[q.role=='science']
        mid=z[z.formal.between(700,3000)]
        red=z[(z.col>=1.04)&(z.formal<5000)]
        out.append(dict(model=model,ap=ap,base=mode,n=len(z),mad=round(scale(z)),mid=round(scale(mid)),red=round(scale(red)),
            nred=len(red),science=round(scale(t)),tmin=round(t.depth.min()),tmax=round(t.depth.max())))
    return out
if __name__=='__main__':
    x=load();summary=[]
    for ap in ['18','20','16','22','14','12','f','g','24']:
        for model in ['I','P','PC','Pc','PQC','C','Pw']:
            s=trial(x,ap,model);summary+=s
            pd.DataFrame(summary).to_csv(EXT/'train_screen.csv',index=False)
        print(ap,flush=True)
