"""Directional, pixel-level companion search in Gaia GDR4 AF CCD windows.

Form an efficient score for a second line profile with a single nonnegative
flux ratio across all transits. Its weighted projection removes an independent
primary brightness, centroid and constant background in *each* AF window.
The score uses neither the measured IPD centroid as a companion constraint
nor a RUWE or acceleration multiplier. All such observables share photons.
"""
from epic211_lsf import *
from epic211_windows import read_img,frame,params,offsets,checkfield
import pandas as pd
from scipy.special import ndtr
import json
def pa_grid(step=5):
    rr=np.array([30,35,40,45,50,55,60,65,70,75,80,85,90,95,100,110,120,130,140,150,
            160,170,180,190,200,215,230,245,260,280,300,320,340,360,385,410,435,460,485,510,540,570,600.])
    return np.repeat(rr,360//step),np.tile(np.arange(0.,360.,step),len(rr))
def project(d,z,rho,pa,ac_sigma=190.):
    # Gaia local scan w axis has PA psi east of north. AC binned over 12
    # pixels of ~176.8 mas. Rotate the sky along both scan coordinates.
    a=np.deg2rad(d['psi'].astype(float)-pa)
    shift=rho*np.cos(a)/d['dw']
    across=rho*np.sin(a)
    def ac(v):return ndtr((1060.-v)/ac_sigma)-ndtr((-1060.-v)/ac_sigma)
    t=ac(z+across)/ac(z)
    return shift,t
def setup(d,gs,arr,kind='full',early=False,cc=None):
    keep=d['full'] if early else d['full']&(dates(d)>START)
    d=d[keep]
    c,z=offsets(d,gs)
    obs,av,f,sky=simplecal(d,c)
    peak=np.nanargmax(obs,axis=1)
    flag=~np.isfinite(c)|(abs(peak-c)>1.3)
    # Do not discard a window because a photocentre is displaced. Recenter
    # anomalous LPCs at the observed maximum for the initial profile fit.
    if flag.any():
        c[flag]=peak[flag]
        z[~np.isfinite(z)]=0.
    h=getcoeff(d,gs,arr,kind)
    h2=h if cc is None else getcoeff(d,gs,arr,kind,np.full(len(d),cc))
    return d,c,z,obs,sky,f,h,h2
def primary(data,window_floor=.012,mode='normal',in_obs=None):
    d,c,z,y,sky,f,h,h2=data
    if in_obs is not None:y=in_obs
    pos,flux,bg,m,sig=window_fit(y,sky,c,f,np.zeros(len(d)),h,4)
    L,V=ev(h,pos)
    shot_var=64.+np.maximum(m+sky[:,None],35.)
    weight=(np.isfinite(y)/(shot_var+(np.maximum(m,0.)*window_floor)**2))
    design=[L,V,np.ones_like(L)]
    if mode=='tilt':design.append((PIX[None,:]-pos[:,None])*.1)
    Z=np.stack(design,axis=-1)
    WZ=Z*weight[:,:,None]
    G=WZ.transpose(0,2,1)@Z
    R=(np.eye(18)*weight[:,None,:]-WZ@np.linalg.solve(G,WZ.transpose(0,2,1)))*flux[:,None,None]**2
    resid=np.nan_to_num((y-m)/flux[:,None])
    score=(R@resid[:,:,None])[:,:,0]
    chi=np.sum(resid*score,axis=1)
    return dict(d=d,c=pos,f=flux,bg=bg,z=z,R=R,wres=score,r=resid,h=h,h2=h2,chi=chi,mask=weight>0)
@njit
def response(h,center,R,wres,delta):
    # For every window first tabulate a one-dimensional function of AL
    # displacement, not a two-dimensional table of synthetic images.
    n=len(center)
    A=np.zeros((n,len(delta)));B=A.copy()
    prof=np.empty(18)
    for k in range(n):
        for l in range(len(delta)):
            cc=center[k]+delta[l]
            x=0.
            for i in range(18):
                item=0.
                j,z=bc(i-cc)
                if 0<=j and j+3<M:
                    for q in range(4):item+=h[k,j+q]*z[q]
                prof[i]=item
                x+=item*wres[k,i]
            y=0.
            for i in range(18):
                t=R[k,i,0]*prof[0]
                for j in range(1,18):t+=R[k,i,j]*prof[j]
                y+=t*prof[i]
            A[k,l]=x
            B[k,l]=max(y,0.)
    return A,B
@njit(inline='always')
def interp(f,j,q):
    # Four-point cubic interpolation in projected separation.
    return f[j]+.5*q*(f[j+1]-f[j-1]+q*((2*f[j-1]-5*f[j]+4*f[j+1]-f[j+2])+q*(-f[j-1]+3*f[j]-3*f[j+1]+f[j+2])))
@njit(inline='always')
def throughput(ms,sig):
    return .5*(math.erf((1060.-ms)/(sig*1.41421356237))+math.erf((1060.+ms)/(sig*1.41421356237)))
import math
@njit
def map_scores(A,B,psi,size,z,rho,pa,groups,ng,step,zero,sig):
    out=np.zeros((ng,2,len(rho)))
    for i in range(len(psi)):
        a=A[i];b=B[i]
        sa,ca=np.sin(psi[i]),np.cos(psi[i])
        invdet=1/throughput(z[i],sig)
        idx=groups[i]
        for k in range(len(rho)):
            x=sa*pa[k,0]+ca*pa[k,1]
            y=sa*pa[k,1]-ca*pa[k,0]
            g=x/(size[i]*step)+zero
            j=int(g)
            assert j>0 and j+2<len(a)
            t=throughput(z[i]+y,sig)*invdet
            out[idx,0,k]+=t*interp(a,j,g-j)
            out[idx,1,k]+=t*t*max(0.,interp(b,j,g-j))
    return out
def scoremap(s,rho,pa,groups=None,step=.125,ac_sigma=190.):
    if groups is None:groups=np.zeros(len(s['d']),int)
    sky=np.stack((rho*np.sin(np.deg2rad(pa)),rho*np.cos(np.deg2rad(pa))),axis=1)
    zero=int(np.ceil(max(rho)/np.min(abs(s['d']['dw']))/step))+3
    delta=step*np.arange(-zero,zero+1)
    a,b=response(s['h2'],s['c'],s['R'],s['wres'],delta)
    return map_scores(a,b,np.deg2rad(s['d']['psi'].astype(float)),s['d']['dw'].astype(float),s['z'].astype(float),
               rho,sky,groups,int(np.max(groups))+1,step,float(zero),ac_sigma)
def norm(a,b):
    return a/np.sqrt(np.maximum(b,1.e-24))
def inspect(u,gs,arr,kind,rho,pa,**options):
    data=setup(u,gs,arr,kind,**options)
    s=primary(data)
    d=s['d'];days=dates(d)
    groups=(days>np.median(np.unique(days))).astype(int)
    a=scoremap(s,rho,pa,groups)
    A,B=a.sum(axis=0)
    z=norm(A,B)
    i,j=np.argmax(z),np.argmin(z)
    row=dict(sid=int(d['sid'][0]),n=len(d),ntrans=len(np.unique(d['tid'])),maxz=z[i],minz=z[j],r=rho[i],pa=pa[i],ratio=A[i]/B[i],
         rneg=rho[j],paneg=pa[j],earlyz=norm(*a[0,:,i]),latez=norm(*a[-1,:,i]),
         z_med=np.median(z),z_rms=np.std(z),chi=np.median(s['chi']),shift=np.median(s['c']-data[1]),flux=np.median(s['f']))
    return row,z,B
def screen(kind='full',role='internal',allstars=False):
    gs=params()
    d=read_img('train'if role=='internal'else role)
    if role=='internal':d=d[internal(d['sid'])]
    ids=np.unique(d['sid'])
    arr=np.load(modelpath(kind,allstars))
    maps=[];inv=[];rows=[]
    rho,pa=pa_grid()
    t=time.time()
    for i,sid in enumerate(ids):
        try:r,z,h=inspect(d[d['sid']==sid],gs,arr,kind,rho,pa)
        except Exception as exc:print('failed',sid,str(exc),flush=True);raise
        maps.append(z);inv.append(h);rows.append(r)
        if i%25==0:print(i,round(time.time()-t,2),flush=True)
    table=pd.DataFrame(rows).set_index('sid').join(gs[['bp_rp','nu_eff_used_in_astrometry','phot_g_mean_mag','ruwe','ipd_gof_harmonic_amplitude']])
    tag=role+'_'+kind
    table.to_csv(ACQ/(tag+'.csv'))
    np.savez_compressed(ACQ/(tag+'.npz'),rho=rho,pa=pa,sid=ids,z=np.stack(maps),b=np.stack(inv))
    print(table[['maxz','minz','z_med','z_rms','chi']].quantile([0,.05,.5,.95,1]).round(2).to_string())
    print(table.nlargest(4,'maxz')[['maxz','minz','r','pa','ratio','earlyz','latez','ruwe','bp_rp']].round(4).to_string())
if __name__=='__main__':
    if sys.argv[1]=='internal':screen(sys.argv[2])
