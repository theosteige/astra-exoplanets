"""Nonlinear difference-image fits using official PRF models and resampled injections.
Never combine overlapping cadences. The data for the noise resampling are
residuals of a separate local pointing+eclipse fit in every pixel.
"""
from hip_prf import *
from dataclasses import dataclass
from scipy.linalg import pinvh
import sys,time
@dataclass
class Frame:
    sec:int
    cad:int
    flux:np.ndarray
    blocks:np.ndarray
    W:np.ndarray
    Q:object
    def grid(self,e,n,pure=False):
        return self.Q(e,n,pure)
def window(sec,cad,px,label,cycle,mode='motion',block=20.,weight='shrink'):
    s=segh(sec,px,label,cycle)
    if s is None:return None
    e,p,k,b,d,u,v=shape(label)
    g=-transit(s.x,p,k,b,d,u,v,exp=cad/86400.,n=3 if cad==120 else 1)/(k*k*1e6)
    cube,a,aperture,wh=px
    idx=np.searchsorted(a['CADENCENO'],s.cad)
    F=cube[idx].astype(float).reshape(len(idx),-1)
    m=np.stack([a[j][idx] for j in ['POS_CORR1','POS_CORR2']],axis=1).astype(float)
    for x in m.T:
        ok=np.isfinite(x)
        if not ok.any():return
        x[~ok]=np.interp(s.x[~ok],s.x[ok],x[ok])
    m-=np.median(m,axis=0)
    X=s.X
    if mode!='linear':X=np.c_[X,m]
    if mode in ('quad','cross'):X=np.c_[X,s.x**2]
    if mode=='cross':X=np.c_[X,m*m,m[:,0]*m[:,1]]
    if mode=='sky':
        sky=a['FLUX_BKG'][idx].reshape(len(idx),-1).mean(1) if 'FLUX_BKG' in a else native(sec)['SAP_BKG'][idx]
        if np.isfinite(sky).all():X=np.c_[X,sky-np.mean(sky)]
    B=np.c_[X,-g]
    inv=np.linalg.pinv(B)
    coef=inv@F
    res=F-B@coef
    pref=np.median(F[g<.02],axis=0).reshape(aperture.shape)
    prf,x,y,cal,fit,pars,T=calibrate(pref,sec,cad)
    ids=np.hypot(x,y)<3.92
    h=ids.ravel()
    total=pref.sum()*pars[2]
    # Image units ppm of total stellar light per pixel for a unit shape.
    r=(res[:,h]*inv[-1,:,None])*(1.e6/total)
    phase=np.floor((s.t-s.t.min())*(1440./block)).astype(int)
    hits=np.zeros((phase.max()+1,h.sum()))
    np.add.at(hits,phase,r)
    hits=hits[np.max(abs(hits),axis=1)>0.]
    hits*=np.sqrt(len(idx)/(len(idx)-len(B.T)))
    C=hits.T@hits
    diag=np.maximum(np.diag(C),np.sum(r*r,axis=0))
    frac={'diag':0.,'shrink':.55,'full':.85}[weight]
    C=frac*C+(1.-frac)*np.diag(diag)
    W=pinvh(C,rtol=1.e-8)
    # Remove a uniform sky difference in each window.
    W-=np.outer(W.sum(0),W.sum(1))/W.sum()
    loss=coef[-1,h]*(1.e6/total)
    def Q(east,north,pure=False):
        dx,dy=np.linalg.solve(T,np.vstack([east,north]).astype(float))
        q=prf(x[ids][None,:]-dx[:,None],y[ids][None,:]-dy[:,None])
        if not pure:q+=(cal-fit)[ids][None,:]/pars[2]
        return q
    return Frame(sec,cad,loss,hits,W,Q)
def frames(select='primary',label='long',**kw):
    rows=[]
    for sec in (30,97,107,108):
        if sec==97 and select=='only120':continue
        cad=20 if sec==97 or (select=='prefer20' and sec!=30) else 120
        px=pix(sec) if cad==20 else pixel_data(sec)
        for cy,_ in tcenters(sec,label):
            a=window(sec,cad,px,label,cy,**kw)
            if a is not None:rows.append(a)
        del px
    return rows
def survey(arr,tag,ns=0,pure=False,seed=584100,shared=True,width=22.,step=.5):
    x=np.arange(-width,width+.1*step,step)
    gx,gy=np.meshgrid(x,x);east,north=gx.ravel(),gy.ravel();j0=len(east)//2
    nsim=ns*5
    rng=np.random.default_rng(seed)
    rv=np.repeat([0.,2.,5.,10.,15.],ns)
    phase=rng.uniform(0.,2*np.pi,nsim)
    de,dn=rv*np.cos(phase),rv*np.sin(phase)
    den=np.zeros(len(east))
    num=np.zeros((nsim+1,len(east)))
    raw=np.zeros_like(num)
    sub=[]
    for frame in arr:
        M=frame.grid(east,north,pure=pure)
        A=M@frame.W
        z=np.einsum('ij,ij->i',A,M)
        assert z.min()>0
        y=frame.flux[None,:]
        if nsim>0:
            fake=frame.grid(de,dn,pure=True)*730.
            fake+=rng.choice([-1.,1.],size=(nsim,len(frame.blocks)))@frame.blocks
            y=np.vstack([y,fake])
        u=y@A.T
        raw+=np.maximum(u,0.)**2/z
        den+=z;num+=u
        j=np.argmax(u[0]/np.sqrt(z))
        sub.append(dict(tag=tag,sec=frame.sec,cad=frame.cad,s0=u[0,j0]/np.sqrt(z[j0]),peak=u[0,j]/np.sqrt(z[j]),de=east[j],dn=north[j]))
    stat=(num/np.sqrt(den)) if shared else np.sqrt(raw)
    peak=stat.argmax(1);jj=np.arange(len(peak))
    xm,ym=east[peak],north[peak]
    v=stat[jj,peak];r=np.hypot(xm,ym)
    delta=v*v-stat[:,j0]**2
    loc=int(peak[0])
    np.savez_compressed(PXDIR/(tag+'_prfgrid.npz'),x=x,z=stat[0].reshape(gx.shape),den=den.reshape(gx.shape),local=num[0].reshape(gx.shape))
    row=dict(tag=tag,n=len(arr),east=xm[0],north=ym[0],sep=r[0],peak=v[0],host=stat[0,j0],delta=delta[0],
             host_ppm=num[0,j0]/den[j0],formal_ppm=1./np.sqrt(den[j0]),outside=abs(xm[0])==width or abs(ym[0])==width)
    if nsim>0:
        sims=pd.DataFrame(dict(tag=tag,rt=rv,et=de,nt=dn,recovered=r[1:],e=xm[1:],n=ym[1:],peak=v[1:],delta=delta[1:]))
        sims['err']=np.hypot(sims.e-sims.et,sims.n-sims.nt)
        sims['asclose']=sims.recovered<=row['sep']
        sims['boundary']=(abs(sims.e)>=width)|(abs(sims.n)>=width)
        sims['ascentral']=sims.delta<=row['delta']
        sims.to_parquet(PXDIR/(tag+'_prfsim.parquet'),index=False)
        r0=sims[sims.rt==0.]
        row.update(r50=r0.err.median(),r95=r0.err.quantile(.95),btlo=(r0.delta>=row['delta']).mean())
        print(tag,sims.groupby('rt').agg(n=('e','size'),err50=('err','median'),med=('recovered','median'),nclose=('asclose','sum'),ncentral=('ascentral','sum'),edge=('boundary','sum')).round(3).to_string(),flush=True)
    print('obs',tag,round(row['sep'],2),round(row['delta'],2),round(row['host_ppm'],2),flush=True)
    return row,sub
CASES={
    'base':('long','primary','motion',20.,'shrink',False,True),
    'raw':('long','primary','linear',20.,'shrink',False,True),
    'alternate':('long','prefer20','motion',20.,'shrink',False,True),
    'pure':('long','primary','motion',20.,'shrink',True,True),
    'hour':('long','primary','motion',60.,'shrink',False,True),
    'quad':('long','primary','quad',20.,'shrink',False,True),
    'sky':('long','primary','sky',20.,'shrink',False,True),
    'diag':('long','primary','motion',20.,'diag',False,True),
    'full':('long','primary','motion',20.,'full',False,True),
    'variable':('long','primary','motion',20.,'shrink',False,False),
    'short':('long','only120','motion',20.,'shrink',False,True),
    'nonlin':('long','primary','cross',20.,'shrink',False,True),
    'b':('b','primary','motion',20.,'shrink',False,True),
    'c':('c','primary','motion',20.,'shrink',False,True)}
def run(tags):
    for name in tags:
        label,sel,mode,block,w,pure,shared=CASES[name]
        t=time.monotonic()
        arr=frames(sel,label,mode=mode,block=block,weight=w)
        n=1024 if name=='base' else (400 if name in ['alternate','hour','diag','quad'] else 0)
        r,s=survey(arr,name,n,pure=pure,shared=shared)
        print(name,'seconds',round(time.monotonic()-t,2),flush=True)
        pd.DataFrame([r]).to_csv(PXDIR/(name+'_prfrow.csv'),index=False)
        pd.DataFrame(s).to_csv(PXDIR/(name+'_prfsub.csv'),index=False)
    a=pd.concat([pd.read_csv(i) for i in sorted(PXDIR.glob('*_prfrow.csv'))],ignore_index=True)
    a.to_csv(OUT/'prf_summary.csv',index=False);print(a.round(2).to_string(index=False))
    pd.concat([pd.read_csv(i) for i in sorted(PXDIR.glob('*_prfsub.csv'))],ignore_index=True).to_csv(OUT/'prf_single.csv',index=False)
if __name__=='__main__':run(sys.argv[1:] or list(CASES))

