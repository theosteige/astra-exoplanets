"""Signed companion response on calibrated Gaia Sky Mapper data.
A robust per-visit score clips the contribution of any cosmic ray. The
score is a ranking statistic. It is not a Gaussian tail probability.
"""
from epic211_sky_psf import *
from numba import njit
GRID=np.arange(350.,1901.,50.)
PA=np.arange(0.,360.,3.)
TIME=np.array([.0])
def kernel_params():
    return np.array(json.loads((BASE/'response.json').read_bytes())['params'])
def lut():
    a=kernel_params()
    z=np.arange(14337)/1024.
    uu=slab(z,a[2]);vv=slab(z,a[3])
    ww=slab(z,a[5]);hh=slab(z,a[6])
    return np.stack([(1.-a[4])*uu,vv,a[4]*ww,hh])
def geometry(d,x,y):
    psi=np.deg2rad(d['psi'])
    s,c=np.sin(psi),np.cos(psi)
    ax,az,bx,bz=[d[k]for k in ('dw','saw','saz','dz')]
    det=ax*bz-bx*az
    xa,ya=kernel_params()[:2]
    return np.column_stack((x+xa,y+ya,(s*bz+c*az)/det,(c*bz-s*az)/det,(-c*ax-s*bx)/det,(s*ax-c*bx)/det))
def angular(R,A):
    return np.stack([np.sin(np.deg2rad(A))*R,np.cos(np.deg2rad(A))*R],axis=-1)
def projection(G,xy):
    x=G[:,0,None]+G[:,2,None]*xy[...,0]+G[:,3,None]*xy[...,1]
    y=G[:,1,None]+G[:,4,None]*xy[...,0]+G[:,5,None]*xy[...,1]
    return x,y
@njit
def scores(G,off,A,B,L,wide=False):
    n=len(A)
    # off is either common for all transits or a sky-position trajectory.
    assert len(off)==1 or len(off)==n
    out=np.zeros((off.shape[1],7))
    for i in range(n):
        side=1 if i<n//2 else 2
        idx=i if len(off)>1 else 0
        for j in range(off.shape[1]):
            east=off[idx,j,0];north=off[idx,j,1]
            x=G[i,0]+G[i,2]*east+G[i,3]*north
            y=G[i,1]+G[i,4]*east+G[i,5]*north
            if x< -2. or x>21. or y< -2. or y>4.:continue
            num=var=0.
            for az in range(3):
                iz=min(14336,int(1024*abs(az-y)+.5))
                l1=L[1,iz];l3=L[3,iz]
                for k in range(max(2,int(x)-5),min(18,int(x)+7)):
                    if k==9 or k==10 or (wide and (k==8 or k==11)):continue
                    ix=min(14336,int(1024*abs(k-x)+.5))
                    amp=L[0,ix]*l1+L[2,ix]*l3
                    z=3*(k-2 if k<9 else k-4)+az
                    num+=amp*A[i,z]
                    var+=amp*amp*B[i,z]
            # Clip the signed score per observation. This bound is
            # deliberately separate from the per-pixel bound in weights.
            bound=10.*np.sqrt(var)
            out[j,side]+=min(max(num,-bound),bound)
            out[j,side+2]+=var
            out[j,5]+=num
            out[j,6]+=1. if var>10000. else 0.
    for j in range(len(out)):
        u,v=out[j,3],out[j,4]
        e,l=out[j,1],out[j,2]
        out[j,0]=(e+l)/np.sqrt(u+v+1.e-20)
        out[j,1]=e/np.sqrt(u+1.e-20)
        out[j,2]=l/np.sqrt(v+1.e-20)
        out[j,3]=1./np.sqrt(u+v+1.e-20)
        out[j,4]=np.sqrt(max(0.,min(u,v))/(u+v+1.e-20))
        out[j,5]/=(u+v+1.e-20)
    return out
def weights(u,s,f,cap=20.):
    iv=f[:,None]/s
    return np.clip(u/s,-cap,cap)*iv,iv*iv
def field(d,g,x,y,mode='full',raw=None,col=None):
    u,s,f=residual(d,g,x,y,'full' if mode=='wide' else mode,raw,col)
    h=geometry(d,x,y)
    a,b=weights(u,s,f)
    return h,a,b
def map_one(d,g,x,y,mode='full',wide=False):
    G,A,B=field(d,g,x,y,mode)
    rho,pa=np.meshgrid(GRID,PA,indexing='ij')
    xy=angular(rho.ravel(),pa.ravel())
    z=scores(G,xy[None,:,:],A,B,lut(),wide)
    results=pd.DataFrame(z,columns='score early late se balance ratio nstrong'.split())
    results['r']=rho.ravel()
    results['pa']=pa.ravel()
    return results
def judge(tab,sign,th=12.,half=3.):
    return ((sign*tab['score']>=th)&(sign*tab['early']>=half)&(sign*tab['late']>=half)&
            (tab['balance']>=.25)&(tab['nstrong']>=8.))
def select(tab,sign):
    live=(tab['balance']>=.25)&(tab['nstrong']>=8.)
    # Report strongest peak even if it fails the separate half tests.
    if not live.any():return dict(z=0.,passed=False,passed15=False,n=0)
    k=(sign*tab.loc[live,'score']).idxmax()
    q=tab.loc[k]
    return dict(z=sign*q.score,r=q.r,pa=q.pa,e=sign*q.early,l=sign*q.late,ratio=q.ratio,se=q.se,
                passed=bool(judge(tab,sign).any()),passed15=bool(judge(tab,sign,15.).any()))
def run(which,mode='full'):
    gtag='train' if which=='check'else which
    raw,g=data(gtag)
    d,x,y=clean(raw,g)
    sids=g.index.to_numpy()
    if which=='check':sids=sids[internal(sids)]
    assert which in ['check','sea','target','null']
    rows=[]
    tick=time.time()
    for i,sid in enumerate(sids):
        j=d['sid']==sid
        n=int(j.sum())
        meta=dict(sid=sid,n=n,g=g.loc[sid,'phot_g_mean_mag'],nu=g.loc[sid,'nu_eff_used_in_astrometry'])
        if n<12:
            rows.append(dict(**meta,status='insufficient'))
            continue
        tab=map_one(d[j],g,x[j],y[j],mode,wide=mode=='wide')
        if which=='target':
            tab.to_csv(BASE/f'map_{mode}.csv',index=False,float_format='%.10g')
        for s in (1,-1):
            result=select(tab,s)
            item=dict(**meta,sign=s,**result,status='ok')
            if which=='sea':
                h=g.loc[sid];pa=h.PA;rho=h.Rho
                delta=np.sqrt((tab.r-rho)**2+2.*rho*tab.r*(1.-np.cos(np.deg2rad(tab.pa-pa))))
                item.update(ref_r=rho,ref_pa=pa,dm=h.contrast,ref_ratio=h.ratio_ref,nsec=h.nsec)
                if np.isfinite(delta).any():
                    best=tab.loc[delta.idxmin()]
                    item.update(zref=s*best.score,eref=s*best.early,lref=s*best.late,fit_ratio=best.ratio,
                        recovered=bool((judge(tab,s)&(delta<175.)).any()),recovered15=bool((judge(tab,s,15.)&(delta<175.)).any()))
            rows.append(item)
        if i%25==0:print(which,mode,i,len(sids),round(time.time()-tick,2),flush=True)
    report=pd.DataFrame(rows)
    report.to_csv(BASE/f'{which}_{mode}.csv',index=False,float_format='%.12g')
    print(report.groupby('sign').agg({'z':['min','median','max'],'passed':'sum','passed15':'sum','sid':'size'}),flush=True)
    if which=='target':print(report.to_string(index=False))
    if which=='sea':
        r=report.query('sign==1 and nsec==1 and ref_r>=450 and ref_r<=1650')
        print(r.groupby(pd.cut(r.ref_r,[440,700,1000,1400,1650]),observed=True).agg({'sid':'size','recovered':'sum','recovered15':'sum','zref':'median'}),flush=True)
        print(r[r.dm.ge(3.)][['ref_r','ref_pa','dm','zref','fit_ratio','ref_ratio','recovered']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    for t in sys.argv[1].split(','):
        for mode in sys.argv[2].split(','):run(t,mode)
