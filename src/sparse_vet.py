"""Correlated-noise and gap-sensitive follow-up of sparsegrid candidates.
Retrospective fixed-time checks only, including sign-inverted controls.
"""
from sparse_follow import *
from prepare import signals,shape_k,tau,mad
from scipy.special import logsumexp,softmax
from celerite2 import driver,terms,GaussianProcess
from functools import lru_cache
import time,sys
R=Path('results')
V=R/'sparse_vet';V.mkdir(exist_ok=True)
@lru_cache(20)
def raw(tic,rad,mass):
    data=[]
    v=signals(tic)
    for file in sorted((CURVE/str(tic)).glob('*.npz')):
        sec=int(file.stem)
        with np.load(file) as h:
            d={k:h[k].astype('d') for k in ['TIME','PDCSAP_FLUX','PDCSAP_FLUX_ERR','SAP_FLUX','SAP_FLUX_ERR','QUALITY','CADENCENO','SAP_BKG','POS_CORR1','POS_CORR2']}
        t=d['TIME'];ok=np.isfinite(t)&(d['QUALITY']==0)
        block=np.zeros_like(ok)
        for s in v.itertuples():block|=shape_k(t,s,tau(rad,mass),ratio=1.65)
        data.append((sec,d,ok,block,np.nanmin(t),np.nanmax(t)))
    return data
def select():
    a=pd.read_parquet(R/'sparse_all.parquet')
    a['rid']=a.index
    b=a[a.clean&(a.dr>.43)&(a.dr<1.6)&(a['rank']>6.9)&(a['diff']>.9)&a.similar.isna()].copy()
    stars=pd.read_csv(R/'transit_hosts.csv')
    m=b.merge(stars[['tic','mass']],on='tic',validate='m:1')
    return m
def bundle(x,good,y,e,cad,bin_n=4):
    idx=np.flatnonzero(good)
    if len(idx)<30:return
    groups=(cad[idx]//bin_n).astype(int)
    g,j=np.unique(groups,return_inverse=True)
    n=np.bincount(j)
    def rebin(f):return np.bincount(j,weights=f[idx])/n
    v=n>=max(1,bin_n//2)
    return rebin(x)[v],rebin(y)[v],np.sqrt(rebin(e*e)[v]/n[v])
def windows(row,field,bin_n=4,series=None):
    transit=row.duration/24.
    period,epoch=row.period,row.epoch
    span=min(max(3.60*transit,.79),2.30)
    for sec,d,q,blocked,start,end in (raw(row.tic,row.rad,row.mass) if series is None else series):
        t=d['TIME']
        for k in range(int(np.ceil((start-epoch-.7*transit)/period)),int(np.floor((end-epoch+.7*transit)/period))+1):
            mid=epoch+period*k
            y,err=d[field],d[field+'_ERR']
            x=t-mid
            ok=q&(~blocked)&np.isfinite(y+err)&(y>0.)&(err>0.)&(abs(x)<span)
            ii=ok&(abs(x)<.55*transit)
            if ii.sum()<max(6,transit*70.) or ok.sum()<100:continue
            m=np.flatnonzero(ok)
            groups=np.cumsum(np.r_[False,np.diff(t[m])>max(.24,1.35*transit)])
            keep=np.isin(groups,groups[abs(x[m])<.66*transit]);ok[m[~keep]]=False
            m=np.flatnonzero(ok)
            if len(m)<90 or (abs(x[m])>.64*transit).sum()<45:continue
            med=np.median(y[m]);f=(y/med-1.)*1.e6*row.sign
            sig=err/med*1.e6
            wn=mad(np.diff(f[m]))/np.sqrt(2.)
            if wn<3. or wn>3.e5:continue
            sig*=np.clip(wn/np.median(sig[m]),.85,2.5)
            adj=np.roll(f,1)+np.roll(f,-1)
            ok&=~((abs(f-.5*adj)>8.*wn)&(abs(np.roll(f,1)-np.roll(f,-1))<4.*wn))
            b=bundle(x,ok,f,sig,d['CADENCENO'],bin_n)
            if b is None or len(b[0])<24:continue
            left=(ok&(x<-.60*transit)&(x>-1.65*transit)).sum()
            right=(ok&(x>.60*transit)&(x<1.65*transit)).sum()
            cover=(ok&(abs(x)<.5*transit)).sum()/(720.*transit)
            allcov=(ok&(abs(x)<2.*transit)).sum()/(2880.*transit)
            m0=(abs(x)<.5*transit)&q
            k_m=(m0&blocked).sum()/(720.*transit)
            yield (dict(sec=sec,cycle=k,t=mid,left=left,right=right,wn=wn,cov=cover,fullcov=allcov,
                blockfrac=k_m,gap=np.diff(b[0]).max(),nbin=len(b[0])),b)
def grid(x,y,err,d,steps=False):
    ds=np.array([.77,1.,1.27,1.55])*d
    H=np.maximum(0.,np.minimum(1.,(.5-abs(x[:,None])/ds)/.125))
    # Additional baselines for each discontinuity, only in the step sensitivity test.
    X=np.column_stack([np.ones(len(x)),x])
    if steps:
        for j in np.flatnonzero(np.diff(x)>.09):
            if j>8 and j+9<len(x):X=np.c_[X,np.arange(len(x))>j]
    Y=np.ascontiguousarray(np.column_stack([y,H,X]),dtype='d')
    Z=np.empty_like(Y)
    terms_all=[]
    for amp in np.geomspace(8.,48000.,11):
        for rho in np.geomspace(.020,2.7,7):
            gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
            gp.compute(x,diag=err*err)
            driver.solve_lower(gp._t,gp._c,gp._U,gp._W,Y,Z)
            B=Z.T@(Z/gp._d[:,None])
            m=1+len(ds)
            A=B[m:,m:]
            G=B[:m,:m]-B[:m,m:]@np.linalg.solve(A,B[m:,:m])
            l0=-.5*(np.log(gp._d).sum()+np.linalg.slogdet(A)[1]+G[0,0])
            terms_all.append(np.stack((np.full(len(ds),l0),-G[0,1:],np.diag(G)[1:])))
    return np.stack(terms_all,axis=1)
def score(row,field='PDCSAP_FLUX',steps=False,series=None):
    visits=[];terms_list=[]
    for info,data in windows(row,field,series=series):
        G=grid(*data,row.duration/24.,steps)
        visits.append(info);terms_list.append(G)
    if not visits:return None,None
    # Marginalize over one depth and width for all transits and a distinct
    # time-correlated noise model for each window. Equal log weights.
    L,B,C=np.stack(terms_list,axis=1)
    depths=np.geomspace(6.,130000.,108)
    surface=logsumexp(L[:,:,:,None]+(B[:,:,:,None]-.5*C[:,:,:,None]*depths)*depths,axis=1)
    surface-=logsumexp(L,axis=1)[:,:,None]
    mz=surface.sum(0)
    lk=logsumexp(mz)-np.log(mz.size)
    j,h=np.unravel_index(mz.argmax(),mz.shape)
    values=[]
    scale=5.e3
    for z,v in enumerate(visits):
        var=1./(C[z,:,j]+1./scale**2);dep=B[z,:,j]*var
        logs=L[z,:,j]+.5*(dep*B[z,:,j]+np.log(var/scale**2))
        w=softmax(logs)
        d=w@dep;sig=np.sqrt(w@(var+(dep-d)**2))
        values.append(dict(**v,dep=d,err=sig,z=d/sig,ln_gain=surface[z,j,h]))
    a=pd.DataFrame(values)
    strong=a.loc[a.ln_gain.idxmax()]
    keep=(a.sec!=strong.sec).to_numpy()
    drop=mz-surface[~keep].sum(0)
    dl=logsumexp(drop)-np.log(mz.size)
    pred=strong.ln_gain if keep.sum() else np.nan
    out=dict(nev=len(a),nsec=a.sec.nunique(),ddep=depths[h],mult=[.77,1.,1.27,1.55][j],lnz=lk,ln1=dl,
             great=pred,weak=a.ln_gain.min(),zpos=(a.z>0.).sum(),z3=(a.z>=3.).sum(),z2=(a.z>2.).sum(),zmin=a.z.min(),zmax=a.z.max(),n75=(a.fullcov>.75).sum(),n80=(a['cov']>.80).sum(),mincov=a['cov'].min(),ks=a.blockfrac.max(),mr=a.wn.median())
    return out,a
def run(r,force=False):
    path=V/f'{r.rid}.json'
    if path.exists() and not force:return
    summary=dict(rid=r.rid,tic=r.tic);allrows=[]
    for lab,field,steps in [('pdc','PDCSAP_FLUX',False),('sap','SAP_FLUX',False),('step','PDCSAP_FLUX',True)]:
        info,a=score(r,field,steps)
        if info:
            summary.update({lab+'_'+k:float(v) for k,v in info.items()})
            allrows.append(a.assign(rid=r.rid,tic=r.tic,case=lab))
    if allrows:
        x=pd.concat(allrows,ignore_index=True)
        x.to_csv(path.with_suffix('.csv'),index=False)
    path.write_text(json.dumps(summary))
    return summary
def total():
    v=select();x=pd.DataFrame([json.loads(p.read_text()) for p in sorted(V.glob('*.json'))])
    z=v.merge(x,on=['tic','rid'],validate='1:1')
    z['overall']=np.minimum(z.pdc_lnz,z.step_lnz)+.6*z.pdc_ln1+.2*z.sap_lnz
    z=z.sort_values('overall',ascending=False)
    z.to_csv(R/'sparse_red.csv',index=False,float_format='%.10g')
    return z
def display(z):
    print(z[['tic','hostname','period','mintr','sign','z','pdc_lnz','pdc_ln1','pdc_zmin','pdc_z3','pdc_nev','step_lnz','sap_lnz','pdc_n75','pdc_ks']].round(2).to_string(index=False))
if __name__=='__main__':
    jobs=select().sort_values(['tic','rid'])
    if 'all' in sys.argv:tab=jobs
    else:tab=jobs[jobs.tic.isin([int(i) for i in sys.argv[1:] if i.isdecimal()])]
    t=time.monotonic()
    for i,r in enumerate(tab.itertuples()):
        run(r)
        if i%25==0:print(i,'/',len(tab),'elapsed',round(time.monotonic()-t,1),flush=True)
    a=total()
    print('scores',len(a),a.tic.nunique(),flush=True)
    display(a.drop_duplicates(['tic','sign']).head(10))
