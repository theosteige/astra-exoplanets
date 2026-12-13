"""An out-of-fit stress test of the September 2018 overlap of b and P40.
This was an engineering experiment, not approved science time. Results are
illustrative and are not used in the reference inference or validation inputs.
"""
from hip_pixels import *
from hip_chain import DRAWS
from hip_auxlikelihood import basis,robust,fixed,grid,projector
from hip_skypatrol import DEST as SKY
from scipy.special import logsumexp,softmax
from functools import lru_cache
import time,sys
DST=OUT/'engineering'
DST.mkdir(exist_ok=True)
@lru_cache(None)
def data():
    a=native(3)
    i=np.flatnonzero((a['QUALITY']&4)>0)[0]
    keep=(a['QUALITY']==128)&(np.arange(len(a['TIME']))<i)&np.isfinite(a['TIME']+a['SAP_FLUX'])
    assert keep.sum()==356
    cad=a['CADENCENO'][keep];t=a['TIME'][keep]
    xy=np.column_stack([a[k][keep] for k in ('MOM_CENTR1','MOM_CENTR2')])
    xy-=np.median(xy,axis=0)
    mtab=pd.read_csv(OUT/'comparison_3.csv')
    ids=[HIP];rates=[a['SAP_FLUX'][keep]]
    for tic in mtab.tic:
        with np.load(IN/'controls'/'3'/f'{tic}.npz') as z:
            idx=np.minimum(np.searchsorted(z['CADENCENO'],cad),len(z['TIME'])-1)
            valid=(z['CADENCENO'][idx]==cad)&(z['QUALITY'][idx]==128)
            y=np.where(valid,z['SAP_FLUX'][idx].astype(float),np.nan)
        ok=(y>0)&np.isfinite(y)
        if ok.mean()<.965:continue
        y=np.interp(t,t[ok],y[ok])
        if robust(y)/np.median(y)>.02 or np.max(abs(y/np.median(y)-1))>.06:continue
        if np.std(y)/np.std(np.diff(y))>=2:continue
        ids.append(tic);rates.append(y)
    M=np.array(rates)
    M=(M/np.median(M,axis=1)[:,None]-1.)*1.e6
    cm=np.median(M[1:],axis=0)
    clip=(abs(cm)<2500.)&(np.linalg.norm(xy,axis=1)<.024)
    assert clip.mean()>.8
    return t,M,xy,cm,np.asarray(ids),clip,keep
@lru_cache(None)
def samples(name,ns,seed,initial):
    files=sorted(DRAWS.glob(name+'_rep?.parquet'))
    assert files and (initial or len(files)==4),files
    names=['p','t0','impact','u','v','k','dur','depth_ppm']
    sample=pd.concat([pd.read_parquet(p,columns=names).sample(n=ns//len(files),random_state=seed+7*i)
                      for i,p in enumerate(files)],ignore_index=True)
    return sample.sample(frac=1.,random_state=seed+19041).reset_index(drop=True)
def profile(t,source,ns,seed,shift,exposure=120.,initial=False):
    z=samples(source,ns,seed,initial)
    cyc=-1 if source.startswith('b_') else -71
    dt=np.random.default_rng(seed).normal(0,shift/1440.,len(z))
    rows=[]
    for j,r in enumerate(z.itertuples()):
        off=t-(r.t0+cyc*r.p+dt[j])
        g=-transit(off,r.p,r.k,r.impact,r.dur,r.u,r.v,exp=exposure/86400.,n=(5 if exposure<150 else 21))
        rows.append(g)
    G=np.array(rows).T
    return G,z
def templates(t,ns=2048,seed=71314,timing=(5.,15.),exposure=120.,initial=False):
    B,b=profile(t,'b_gp_high',ns,seed,timing[0],exposure,initial)
    H,h=profile(t,'hybrid_gp_high',ns,seed+2917,timing[1],exposure,initial)
    def ref(y,name,n):
        z=np.array([y.t0+n*y.p,y.impact,y.u,y.v,y.k,y.dur,y.depth_ppm]).T
        z=(z-np.median(z,axis=0))/np.std(z,axis=0)
        return np.argmin((z*z).sum(1))
    ib=ref(b,'b',-1); ih=ref(h,'L',-71)
    # Representative posterior shapes at the median ephemerides for linear depth checks.
    def nominal(z,i,n):
        yy=z.iloc[i];tc=np.median(z.t0+n*z.p)
        return -transit(t-tc,yy.p,yy.k,yy.impact,yy.dur,yy.u,yy.v,exp=exposure/86400.,n=11)/yy.depth_ppm
    b0=nominal(b,ib,-1);h0=nominal(h,ih,-71)
    return dict(B=B,H=H,gb=b0,gh=h0,DB=np.median(b.depth_ppm),DH=np.median(h.depth_ppm),
                tb=np.median(b.t0-b.p),th=np.median(h.t0-71*h.p))
def subset(d,m):
    return {k:(v[m] if isinstance(v,np.ndarray)else v) for k,v in d.items()}
def predict(t,y,X,s,temp,red='reference'):
    # Whiten each individual transit realization. For the two hypotheses, the
    # exact same draws of b, local baseline and GP priors are integrated.
    B,H=temp['B'],temp['H']
    N=min(B.shape[1],H.shape[1])
    B=B[:,:N];H=H[:,:N]
    Y=np.column_stack([y[:,None]+B,y[:,None]+B+H])
    L=[]
    for amp,rho in grid(red):
        c,op=projector(t,X,s,amp,rho)
        Z=op(Y)
        L.append((c-.5*np.einsum('ij,ij->j',Z,Z)).reshape(2,N))
    logp=logsumexp(np.array(L),axis=0)
    l0,l1=logsumexp(logp,axis=1)
    dh=logsumexp(logp[:,:N//2],axis=1);dh=dh[1]-dh[0]
    W=softmax(logp[1])
    return dict(log_gain=l1-l0,half=dh,mc_eff=1./(W@W),nmc=N)
def summary(t,y,X,s,temp,red='reference',predictive=True):
    gh=temp['gh'];gb=temp['gb']
    h,lc=fixed(t,y,np.c_[X,gb],s,gh,ref=temp['DH'],red=red,out=True)
    b=fixed(t,y,np.c_[X,gh],s,gb,ref=temp['DB'],red=red)
    q=fixed(t,y+temp['DB']*gb,X,s,gh,ref=temp['DH'],red=red)
    h.update(bdepth=b['depth'],blo=b['lo'],bhi=b['hi'],fixed_depth=q['depth'],
             fixed_delta=q['delta'],fixed_lo=q['lo'],fixed_hi=q['hi'],d0=temp['DH'],db0=temp['DB'],n=len(t))
    if predictive:h.update(predict(t,y,X,s,temp,red))
    return h,lc
def pca(y,n):
    y=y-np.mean(y,axis=0)
    sig=np.std(np.diff(y,axis=0),axis=0)
    z=y/np.maximum(sig,1.e-10)
    dd,U=np.linalg.eigh(z.T@z)
    return z@U[:,-n:]
def weights(y):
    return np.full(len(y),robust(np.diff(y))/np.sqrt(2.))
def cases(m,ref):
    t,M,xy,cm,ids,clip,keep=data()
    t=t[m];M=M[:,m];xy=xy[m];cm=cm[m];base=basis(t)
    pc=pca(M[1:].T,5)
    q=np.c_[xy,xy*xy,xy[:,0]*xy[:,1]]
    # Median correction is an equal additive fractional flux correction.
    for key,mod,x,red in [
            ('reference',M[0]-cm,base,'reference'),
            ('wide_covariance',M[0]-cm,base,'broad'),
            ('quiet_covariance',M[0]-cm,base,'small'),
            ('quadratic',M[0]-cm,basis(t,2),'reference'),
            ('raw',M[0],base,'reference'),
            ('float_common',M[0],np.c_[base,cm],'reference'),
            ('pc3',M[0],np.c_[base,pc[:,-3:]],'reference'),
            ('pc5',M[0],np.c_[base,pc],'reference'),
            ('centroid',M[0]-cm,np.c_[base,q],'reference'),
            ('median_pc3',M[0]-cm,np.c_[base,pc[:,-3:]],'reference')]:
        yield key,mod,x,red
def analysis(ns,seed,initial):
    t,M,xy,cm,ids,m,keep=data()
    print('surviving',m.sum(),len(t),'reference stars',len(ids)-1,'time range',t[m].min(),t[m].max(),flush=True)
    gfull=templates(t,ns,seed,initial=initial)
    D=subset(gfull,m)
    print('clock b',D['tb'],D['DB'],'P40',D['th'],D['DH'],flush=True)
    out=[];series=pd.DataFrame(dict(btjd=t[m],raw=M[0,m],x=xy[m,0],y=xy[m,1],cm=cm[m],b=D['gb']*D['DB'],outer=D['gh']*D['DH']))
    def do(key,t,v,X,g,r='reference',sv=True):
        z,line=summary(t,v,X,weights(v),g,r,True)
        row=dict(case=key,**z)
        print(key, 'gain',round(z['log_gain'],3),'depth',round(z['depth']),'+/-',round(z['lo']),
              'b',round(z['bdepth']),'+/-',round(z['blo']),'ess',round(z['mc_eff']),flush=True)
        out.append(row)
        if sv:series[key+'_projected']=line
    for k,v,X,r in cases(m,D):do(k,t[m],v,X,D,r)
    do('all_points',t,M[0]-cm,basis(t),gfull,sv=False)
    for timing in [(0.,0.),(10.,30.)]:
        g=templates(t[m],ns,seed,timing=timing,initial=initial)
        do('ttv_%g_%g'%timing,t[m],M[0,m]-cm[m],basis(t[m]),g)
    # An alternative FFI processing, with 30-minute integration and the same posterior samples.
    q=pd.read_csv(SKY/'tess_windows.csv') if (SKY/'tess_windows.csv').exists() else pd.read_parquet(SKY/'tess_windows.parquet')
    u=q[(q.tic==HIP)&(q.sector==3)&(q.quality.astype(int)&49335==0)].sort_values('time')
    tt=u.time.to_numpy()
    h=templates(tt,ns,seed,exposure=1800.,initial=initial)
    a=pd.read_csv(SKY/'tess_series.csv')
    b=a.query("sec==3 and method=='differential' and filter=='default'").sort_values('time')
    assert len(b)==len(u) and np.allclose(tt,b.time,atol=1e-8,rtol=0.)
    f=(u.flux.to_numpy()/u.flux.median()-1)*1.e6
    for name,f2 in [('ffi_raw',f),('ffi_diff',f-b.common.to_numpy())]:
        sig=np.maximum(weights(f2),u.flux_err.to_numpy()/u.flux.median()*1.e6)
        z,line=summary(tt,f2,basis(tt),sig,h)
        out.append(dict(case=name,**z))
    suffix='_trial' if initial else ''
    pd.DataFrame(out).to_csv(DST/('models'+suffix+'.csv'),index=False)
    series.to_csv(DST/('series'+suffix+'.csv'),index=False)
    return pd.DataFrame(out)


def controls(ns,seed,initial):
    t,M,xy,cm,ids,m,keep=data()
    t=t[m];M=M[:,m];X=basis(t)
    T=templates(t,ns,seed,initial=initial)
    rows=[]
    for j,tic in enumerate(ids):
        # Estimating a control's baseline never includes the target.
        c=np.median(M[(ids!=tic)&(ids!=HIP)],axis=0)
        obs=M[j]-c
        # Add only the expected known planet to controls, then compare the
        # two predictions as for the target, including uncertainty in b.
        if tic!=HIP:obs=obs-T['gb']*T['DB']
        h,lc=summary(t,obs,X,weights(obs),T,predictive=False)
        h.update(predict(t,obs,X,weights(obs),T))
        rows.append(dict(tic=int(tic),**h))
    suffix='_trial' if initial else ''
    q=pd.DataFrame(rows)
    q.to_csv(DST/('controls'+suffix+'.csv'),index=False)
    print('Control targets',len(q)-1,'at least as high',sum(q.log_gain.values[1:]>=q.log_gain.iloc[0]),
          'reference, top other',q.log_gain.iloc[0],q.log_gain.iloc[1:].max(),flush=True)
    return q
def pixels(ns,seed,initial):
    t,M,xy,cm,ids,m,keep=data()
    t=t[m];cm=cm[m]
    cube,aux,mask,h=pixel_data(3)
    cube=cube[keep][m].copy()
    yy,xx=np.indices(mask.shape);rr=np.hypot(xx-(h['CRPIX1']-1),yy-(h['CRPIX2']-1))
    T=templates(t,ns,seed,initial=initial)
    rows=[]
    # Add a positive or negative artificial loss on the static underlying
    # stellar image. Refit normalized pixel components including that alteration.
    image=np.nanmedian(cube,axis=0)
    flags=np.isfinite(cube).all(0)
    image=image-np.median(image[flags&(rr>4.)])
    mean=mask&flags
    assert mean.sum()==mask.sum()
    for key,ap in [('spoc',mask),('1.5',rr<1.5),('2',rr<2.),('2.5',rr<2.5),('3',rr<3.),('3.5',rr<3.5)]:
        use=ap&flags
        for ppm in [0.,-800.,400.,800.]:
            signals=cube[:,use]-ppm*1.e-6*T['gh'][:,None]*image[use]
            y=signals.sum(1)
            ref=np.median(cube[:,use].sum(1))
            flux=(y/ref-1.)*1.e6
            pc=pca(signals/y[:,None],8)
            for n in [0,3,6]:
                X=basis(t) if not n else np.c_[basis(t),pc[:,-n:]]
                obs=flux-cm
                v,lc=summary(t,obs,X,weights(obs),T,predictive=False)
                v.pop('n')
                if key=='spoc' and n and not ppm:v.update(predict(t,obs,X,weights(obs),T))
                rows.append(dict(ap=key,axes=n,inject=ppm,**v))
    q=pd.DataFrame(rows)
    q['extra']=q.depth-q.groupby(['ap','axes']).depth.transform('first')
    suffix='_trial' if initial else ''
    q.to_csv(DST/('pixels'+suffix+'.csv'),index=False)
    print(q[(q.ap=='spoc')][['ap','axes','inject','depth','lo','hi','extra','bdepth','log_gain']].round(2).to_string(index=False))
    return q
def run(initial,mode):
    z=time.time()
    if mode in ['main','all']:analysis((64 if initial else 2048),71314,initial)
    if mode in ['ctrl','all']:controls((32 if initial else 256),71314,initial)
    if mode in ['pixels','all']:pixels((64 if initial else 1024),71314,initial)
    print('elapsed',round(time.time()-z,1),flush=True)
if __name__=='__main__':run('trial' in sys.argv,sys.argv[1] if len(sys.argv)>1 else 'all')

