"""Paired, physically projected companion tests in Gaia Sky Mapper.

The data at the primary and its existing noise are retained. Re-estimate
background, primary response and weights after adding each secondary.
No completeness interpolation is needed for the orbital experiment.
"""
from epic211_sky_detect import *
from collections import namedtuple
from functools import lru_cache
from scipy.special import ndtr
from numba import njit
Brain=namedtuple('Brain','d g x y G A B L F p mode')
def init(d,g,x,y,mode='full'):
    G,A,B=field(d,g,x,y,mode)
    f=image_inputs(d['image'].astype(float))[1]
    return Brain(d,g,x,y,G,A,B,lut(),f,kernel_params(),mode)
def get(group='target'):
    raw,g=data(group)
    return (*clean(raw,g),g)
def rays(xy,n):
    assert xy.ndim==3 and xy.shape[1] in (1,n)
    return xy if xy.shape[1]==n else np.broadcast_to(xy,(len(xy),n,2))
def nearby(xy):
    # All static tests use the closest available node in PA and radius,
    # with no optimization on the measured image. For a moving trial the
    # midpoint node is held fixed rather than refitting every observation.
    z=xy[:,xy.shape[1]//2]
    angle=np.rad2deg(np.arctan2(z[:,0],z[:,1]))
    return angular(np.clip(np.round(np.hypot(*z.T)/50.)*50.,GRID[0],GRID[-1]),np.round(angle/3.)*3.)[:,None,:]
def testloc(S,xy):
    return scores(S.G,np.ascontiguousarray(xy.transpose(1,0,2)),S.A,S.B,S.L,S.mode=='wide')
@njit
def joint(G,spots,A,B,L,wide):
    n=len(G)
    v=np.zeros((len(spots),7))
    for j in range(len(spots)):
        s=j*n;t=s+n
        h=scores(G,spots[j:j+1].transpose(1,0,2),A[s:t],B[s:t],L,wide)
        v[j,:]=h[0,:]
    return v
def recover(S,xy,sp,ratio,rng,mode='base',throughput=None):
    # xy and sp are arrays of shape (batch, 1 or n_windows, 2).
    p=S.p.copy()
    n=len(S.x);m=len(xy)
    pos=rays(xy,n)
    b=pos[:,:,0];h=pos[:,:,1]
    xx=S.x+S.G[:,2]*b+S.G[:,3]*h
    yy=S.y+S.G[:,4]*b+S.G[:,5]*h
    # We take the central flux as the total flux for this experiment,
    # even though it is usually depleted. Weaken the red PSF further.
    if mode=='base':
        th=.95
    elif mode=='broad':
        p[2]*=1.20;p[3]*=1.15
        p[4]=.235
        p[0]+=.022;p[1]-=.025
        th=.80
    else:raise ValueError(mode)
    if throughput is not None:th=throughput
    im=core_kernel(p,xx.ravel(),yy.ravel()).reshape(m,n,20,3)
    im*=th*S.F[None,:,None,None]*np.abs(ratio)[:,None,None,None]
    # Signed pairs use identical photon noise by sharing an RNG seed.
    if rng is not None:
        im+=rng.standard_normal(size=im.shape)*np.sqrt(im)
    raw=S.d['image'][None,...].astype(float)+np.sign(ratio)[:,None,None,None]*im
    d=np.tile(S.d,m);x=np.tile(S.x,m);y=np.tile(S.y,m)
    u,s,f=residual(d,S.g,x,y,'full' if S.mode=='wide' else S.mode,raw.reshape(n*m,20,3))
    A,B=weights(u,s,f)
    return joint(S.G,np.ascontiguousarray(sp),A,B,S.L,S.mode=='wide')
def good(q,sign=1,threshold=15.,half=3.):
    return (sign*q[:,0]>=threshold)&(sign*q[:,1]>=half)&(sign*q[:,2]>=half)&(q[:,4]>=.25)&(q[:,6]>=8.)
def assess(arr,scale=1.,threshold=15.,half=3.):
    # Demand both actual and pedestal-subtracted scores in both signs.
    # No credit if the observed sky shows an anomaly at this position.
    raw=arr['data']
    ok=(np.abs(raw[:,0])<12.)&(np.abs(arr['exact'][:,0])<12.)
    result=dict(clean=ok)
    for label,v in arr.items():
        if label in ('data','exact'):continue
        sg=-1 if label.endswith('minus')else 1
        change=v.copy()
        change[:,:3]=(change[:,:3]-raw[:,:3])*scale
        result[label]=good(v,sg,threshold,half)&good(change,sg,threshold,half)
    result['pair']=ok&result['plus']&result['minus']
    result['hard']=result['pair']&result['broad']&result['broadminus']
    return result
def experiment(S,xy,dm,faint,seed):
    sp=nearby(xy)
    a=testloc(S,sp);b=testloc(S,xy)
    normal=10.**(-.4*np.maximum(dm,2.5))
    weak=10.**(-.4*np.maximum(faint,2.5))
    out={'data':a,'exact':b}
    for tag,sign,method,f,k in [('plus',1,'base',normal,0),('minus',-1,'base',normal,0),
                          ('broad',1,'broad',weak,1),('broadminus',-1,'broad',weak,1)]:
        out[tag]=recover(S,xy,sp,sign*f,np.random.default_rng(seed+k),mode=method)
    return out
def one(S,rr,angle,dm,seed=88372):
    pos=angular(rr,angle)[:,None,:]
    blocks=[]
    for i in range(0,len(rr),48):
        k=slice(i,i+48)
        blocks.append(experiment(S,pos[k],dm[k],dm[k],seed+i))
    arr={tag:np.concatenate([z[tag]for z in blocks])for tag in blocks[0]}
    ok=assess(arr)
    stiff=assess(arr,scale=.7,threshold=18.,half=4.)
    low=assess(arr,threshold=12.)
    stats=dict(r=rr,pa=angle,dm=dm,**ok,hard18=stiff['hard'],hard12=low['hard'])
    for label,v in arr.items():stats['z_'+label]=v[:,0]
    return pd.DataFrame(stats)
def survey(key='check',mode='full'):
    d,x,y,g=get('train'if key=='check'else key)
    if key=='target':
        sids=g.index
        radius=np.r_[375.,425.,475.,525.,575.,625.,675.,725.,775.,825.,875.,925.,975.,1025.,1075.,1125.,1175.,1225.,1275.,1325.,1375.,1425.,1475.,1525.,1575.,1625.,1675.,1725.,1775.,1825.,1875.]
        rr,angle,dm=[v.ravel()for v in np.meshgrid(radius,np.arange(0.,360.,5.)+1.38,[3.,4.,4.5,5.,5.5,6.,6.5,7.,7.5,8.],indexing='ij')]
    else:
        assert key in ('check','null')
        sids=g.index[internal(g.index.to_numpy())] if key=='check' else g.index
        ref=stars('target').iloc[0]
        # Fixed, non-photometric match to target G and color. Select prior
        # to inspection of the reserved SM profiles or trial scores.
        r=g.loc[sids]
        j=np.argsort((r.phot_g_mean_mag.values-ref.phot_g_mean_mag)**2/.4**2+
                     (r.nu_eff_used_in_astrometry.values-ref.nu_eff_used_in_astrometry)**2/.12**2,kind='stable')
        sids=r.index[j[:12]]
        rr,angle,dm=[v.ravel()for v in np.meshgrid([425.,625.,825.,1025.,1225.,1425.,1625.,1825.],
                np.arange(0.,360.,20.)+1.38,[3.,4.,5.,6.,7.,8.],indexing='ij')]
    rows=[];tick=time.time()
    for it,sid in enumerate(sids):
        k=d['sid']==sid
        if k.sum()<12:
            print('insufficient windows',sid,int(k.sum()),flush=True)
            continue
        S=init(d[k],g,x[k],y[k],mode)
        a=one(S,rr,angle,dm,88372+128*it)
        a['sid']=sid;a['n']=int(k.sum())
        rows.append(a)
        print('injected',key,mode,sid,len(a),round(time.time()-tick,2),flush=True)
    tab=pd.concat(rows,ignore_index=True)
    assert np.isfinite(tab).all().all()
    agg=tab.groupby(['r','dm'],as_index=False).agg(**{c:(c,'mean')for c in 'plus minus broad broadminus pair hard hard18 hard12'.split()},n=('hard','size'))
    agg.to_csv(BASE/f'injection_{key}_{mode}.csv',index=False,float_format='%.10g')
    tab.to_parquet(STORAGE/f'injections_{key}_{mode}.parquet',compression='zstd',index=False)
    summary=tab.groupby(['sid','dm']).agg({'n':'first','plus':'mean','minus':'mean','pair':'mean','hard':'mean','hard18':'mean','hard12':'mean','z_data':'median'})
    summary.to_csv(BASE/f'by_star_{key}_{mode}.csv',float_format='%.10g')
    print(agg.pivot(index='r',columns='dm',values='hard').round(2).to_string(),flush=True)
if __name__=='__main__':
    for key in sys.argv[1].split(','):
        for kind in sys.argv[2].split(','):survey(key,kind)
