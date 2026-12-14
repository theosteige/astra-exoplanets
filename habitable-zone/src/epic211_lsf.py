"""Empirical line response for individual Gaia AF CCDs.

Use reference sources only. Cubic B-splines integrate the measured response
across an AL sample, including the detector, optics and scan smearing. Solve
banded normal equations for color, time and field dependence. Read no target
windows or frozen comparison windows while selecting the nuisance model.
"""
import numpy as np
from numba import njit
from scipy.linalg import solveh_banded
from epic211_windows import read_img,params,offsets,ACQ,OUT,sha
import time,sys
STEP=3
R=11
M=2*R*STEP+5
MID=R*STEP+2
START=330.
BG=4.42*12
PIX=np.arange(18,dtype=float)
def dates(d):
    return (d['tid']>>17)*.0002048/86400.
def internal(ids):
    # Additional holdback strictly inside the training allocation.
    return (ids//128)%11==3
def features(d,x,kind='full',color=None):
    t=dates(d)
    a=((d['tid']&4095)-1000)/1000.
    v=d['dAC'].astype(float)/4.5
    if color is None:color=x['nu_eff_used_in_astrometry'].to_numpy()[x.index.get_indexer(d['sid'])]
    c=(color-1.50)*10
    g=x['phot_g_mean_mag'].to_numpy()[x.index.get_indexer(d['sid'])]-14.8
    feats=[np.ones(len(d)),c,a,a*a-.33,v,v*v-.5]
    penalty=[.0005,2,2,5,4,4]
    if kind!='simple':
        feats.extend([c*c-.4,c*a,g,v*a])
        penalty.extend([9,12,8,6])
    # Piecewise refocusing/throughput and epoch terms. Nuisance intervals,
    # not an assertion of specific hardware events at these dates.
    b=np.searchsorted([480.,625.,710.,850.,925.,1200.,1450.,1710.,1900.,2110.],t)
    for i in range(11):
        feats.append((b==i).astype('d'))
        penalty.append(6.)
    if kind=='wide':
        feats.extend([c*v,c*g,a**3-.6*a,g*a,np.sqrt(d['bg'].astype(float).clip(0,50))/3-1])
        penalty.extend([15,20,12,15,20])
    return np.asarray(np.stack(feats,axis=1),order='C',dtype='d'),np.asarray(penalty)
@njit(inline='always')
def bc(q):
    s=q*STEP+MID
    j=int(np.floor(s))
    a=s-j
    b=1.-a
    return j-1,(b*b*b/6.,(4.-6*a*a+3*a*a*a)/6.,(4.-6*b*b+3*b*b*b)/6.,a*a*a/6.)
@njit
def normal(x,center,y,w,ridge):
    n,p=x.shape
    # Only terms within 3 knots of each other are coupled.
    bins=np.zeros((M,4,p,p))
    f=np.zeros(M*p)
    for i in range(n):
        for j in range(18):
            weight=w[i,j]
            if weight<=0.:continue
            off,weights=bc(j-center[i])
            if off<0 or off+3>=M:continue
            for k in range(4):
                mass=weight*weights[k]
                for u in range(p):
                    f[(off+k)*p+u]+=mass*y[i,j]*x[i,u]
                for l in range(k,4):
                    coef=mass*weights[l]
                    for u in range(p):
                        a=coef*x[i,u]
                        for v in range(p):
                            bins[off+k,l-k,u,v]+=a*x[i,v]
    B=np.zeros((4*p,M*p))
    for k in range(M):
        for u in range(p):
            z=k*p+u
            for r in range(4):
                for v in range(p):
                    if r*p+v>=u:
                        B[r*p+v-u,z]=bins[k,r,u,v]
            B[0,z]+=ridge[u]
    return B,f
@njit
def ev(coeff,center):
    n=len(center)
    f=np.zeros((n,18));der=f.copy()
    for i in range(n):
        for j in range(18):
            q=j-center[i]
            o,w=bc(q)
            if o<0 or o+3>=M:continue
            a=q*STEP+MID-o-1.
            b=1.-a
            wd=(-.5*b*b,1.5*a*a-2*a,2*b-1.5*b*b,.5*a*a)
            for k in range(4):
                f[i,j]+=coeff[i,o+k]*w[k]
                der[i,j]-=coeff[i,o+k]*wd[k]*STEP
    return f,der
def simplecal(d,cen):
    y=d['image'].astype('d')
    sky=d['bg'].astype('d')*BG
    obs=y-sky[:,None]
    avail=np.isfinite(y)
    counts=np.nansum(obs,axis=1)
    return obs,avail,counts,sky
def solve_profile(d,cen,X,ridge,nit=2):
    obs,av,counts,sky=simplecal(d,cen)
    w0=np.clip(counts/130000.,.25,1.55)
    use=(counts>7000.)&(abs(np.nanargmax(obs,axis=1)-cen)<.75)&(cen>4.)&(cen<13.)&np.isfinite(X).all(axis=1)
    use&=d['full']&(dates(d)>START)
    X=np.ascontiguousarray(np.nan_to_num(X))
    w=w0[:,None]*av*use[:,None]
    flux=counts.clip(5000)
    bg=sky*0
    c=cen.copy()
    for it in range(nit):
        y=np.nan_to_num((obs-bg[:,None])/flux[:,None])
        B,f=normal(X,c,y,w,ridge)
        nodes=solveh_banded(B,f,lower=True).reshape(M,len(ridge))
        if it+1==nit:break
        # Improve centering and background without learning a new LSF from
        # the science target. Treat every CCD separately.
        coeff=X@nodes.T
        c,flux,bg,m,s=window_fit(obs,sky,c,flux,bg,coeff,nit=2)
        r=(obs-m)/s
        v=np.nanmean(np.minimum(r*r,100.),axis=1)
        w=w0[:,None]*av*use[:,None]*np.clip(10./v,0.,1.)[:,None]*np.minimum(1.,4./np.maximum(np.abs(np.nan_to_num(r)),.001))
        flux=np.maximum(flux,5000.)
        c=np.clip(c,cen-.15,cen+.15)
    return nodes
def window_fit(obs,sky,start,flux,bg,coeff,nit=3):
    c=start.copy()
    av=np.isfinite(obs)
    for it in range(nit):
        amp,dv=ev(coeff,c)
        model=amp*flux[:,None]+bg[:,None]
        sig=np.sqrt(64.+np.maximum(sky[:,None]+model,30.)+(np.maximum(model,0.)*.012)**2)
        D=np.stack((amp,dv,np.ones_like(amp)),axis=2)
        WA=D*(av/(sig*sig))[:,:,None]
        H=WA.transpose(0,2,1)@D
        R=(WA.transpose(0,2,1)@np.nan_to_num(obs-model)[...,None])[...,0]
        # Weak background constraint in e-, allowing both residual scatter
        # and effective PSF wing throughput variations.
        vb=(35.+0.00035*flux.clip(1000.))**2
        H[:,2,2]+=1/vb
        R[:,2]-=bg/vb
        H[:,0,0]+=1.e-11
        H[:,1,1]+=1.e-11
        b=np.linalg.solve(H,R[...,None])[...,0]
        c+=np.clip(b[:,1]/np.maximum(flux,2000.),-.4,.4)
        flux=np.maximum(flux+b[:,0],1000.)
        bg=bg+b[:,2]
    f,g=ev(coeff,c)
    final=f*flux[:,None]+bg[:,None]
    return c,flux,bg,final,sig
def modelpath(kind,full=False):
    return ACQ/('lsf_'+kind+('_all'if full else '_trial')+'.npy')
def learn(kind,full=False,nit=2):
    x=params()
    d=read_img('train')
    assert set(d['sid']).issubset(set(x.index[x.case=='train']))
    u=d if full else d[~internal(d['sid'])]
    c,ac=offsets(u,x)
    z,ridge=features(u,x,kind)
    arr=np.zeros((126,M,len(ridge)))
    t=time.time()
    for k in range(len(arr)):
        ok=u['det']==k
        if not np.any(ok):continue
        arr[k]=solve_profile(u[ok],c[ok],z[ok],ridge,nit=nit)
        if k%15==0 or k==125:print('det',k,ok.sum(),round(time.time()-t,2),flush=True)
    np.save(modelpath(kind,full),arr,allow_pickle=False)
    print(kind,full,sha(modelpath(kind,full)),flush=True)
def getcoeff(u,x,arr,kind,color=None):
    z,ridge=features(u,x,kind,color)
    out=np.empty((len(u),M))
    for det in np.unique(u['det']):
        w=u['det']==det
        out[w]=z[w]@arr[det].T
    return out
def internal_stats(kind):
    x=params()
    d=read_img('train')
    u=d[internal(d['sid'])&(dates(d)>START)&d['full']]
    c,ac=offsets(u,x)
    arr=np.load(modelpath(kind))
    coeff=getcoeff(u,x,arr,kind)
    obs,av,counts,sky=simplecal(u,c)
    pos,f,b,m,s=window_fit(obs,sky,c,counts,np.zeros(len(c)),coeff)
    df=pos-c
    good=abs(df)<.3
    chi=np.nansum(((obs-m)/s)**2,axis=1)/(av.sum(axis=1)-3.)
    red=x.loc[u['sid'],'nu_eff_used_in_astrometry'].to_numpy()<1.39
    print('valid training holdback stars, windows',np.unique(u['sid']).size,len(u))
    for k,g in [('all',good),('red',good&red),('blue',good&~red)]:
        v=(obs[g]-m[g])/f[g,None]
        print(k,g.sum(),'RMS %',np.nanpercentile(np.sqrt(np.nanmean(v*v,axis=1))*100,[16,50,84,95]).round(4),
              'chi',np.percentile(chi[g],[10,50,90]).round(3),'shift',np.percentile(df[g],[.5,50,99.5]).round(4),flush=True)
if __name__=='__main__':
    if sys.argv[1]in ('learn','full'):learn(sys.argv[2],sys.argv[1]=='full',int(sys.argv[3])if len(sys.argv)>3 else 2)
    if sys.argv[1]in ('learn','check'):internal_stats(sys.argv[2])
