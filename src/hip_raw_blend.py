"""Test fixed Doppler paths in new extractions of 94 public HIRES spectra.
No orbital fit precedes the fixed-track test on the Keck spectra.
All fluxes relative to a rectified optical continuum. The slit and response
function differ from those of TESS and ESPRESSO. Use control offsets and
injections, never the formal white-noise standard error alone.
"""
from hip_raw_extract import EX,HD
from hip_hires_align import esoref,fwidth
from hip_blends import reference,blockproj,C,P,E,V0,VPIX,LINES,ATM
from hip_skystress import temporal
from pathlib import Path
from scipy.ndimage import gaussian_filter1d,uniform_filter1d,binary_dilation
from scipy.interpolate import CubicSpline
from scipy.linalg import pinvh
from functools import lru_cache
import time,sys,warnings
import pandas as pd,numpy as np
DIR=HD/'blend'
DIR.mkdir(exist_ok=True)
CH=1.5 # km/s step of analysis spectrum
VELOCITY=np.arange(-158,158.01,1.)
def orbit(a,k=26.,f=2.,g=-40.,phase=0.):
    return g-k*np.sin((np.asarray(a)-E)*(2.*np.pi/(f*P))+phase)
@lru_cache(None)
def temp(name,sigma=2.18):
    w=esoref()[0]
    full,_,_=reference(name,w[10000:-10000:4])
    a=gaussian_filter1d(full,sigma/VPIX)
    return CubicSpline(np.log(w),a,extrapolate=False)
@lru_cache(None)
def info():
    z=pd.read_csv(HD/'raw_orders.csv')
    z=z[z.valid&(abs(z.bervResidual)<5.)].sort_values(['order','obs'])
    return z
def loadord(n,ab=None):
    sel=info().query('order==@n').copy()
    if ab=='B5':sel=sel[sel.deck==1]
    if ab=='C2':sel=sel[sel.deck==0]
    if ab=='early':sel=sel[sel.t<2300.]
    if ab=='late':sel=sel[sel.t>=2300.]
    if len(sel)<7:return
    # Retain only one estimate for a wavelength in overlapping orders.
    left=max(4000.,356730./(n+.5)) if n>60 else 6548.
    right=min(4720.,356730./(n-.5)) if n>60 else 7880.
    h=[]
    for i in sel.obs:
        with np.load(EX/f'obs{i:02d}.npz') as a:
            h.append([a[k+str(n)].astype('f8') for k in ['w','v','e']])
    lo=max(left,max(a[0][70] for a in h));hi=min(right,min(a[0][-70] for a in h))
    if hi-lo<4.:return
    lg=np.arange(np.log(lo),np.log(hi),CH*1000./C)
    w=np.exp(lg)
    arr=[];err=[]
    for a,y,e in h:
        z=(y>0)&np.isfinite(y+e)
        if z.sum()<1000:raise ValueError('too few valid pixels')
        a0=np.log(a)
        j=np.searchsorted(a0,lg)
        x=CubicSpline(a0,np.interp(a0,a0[z],y[z]))(lg)
        sc=np.interp(lg,a0,e)
        bad=~z[j]|~z[j-1]|~np.isfinite(sc+x)
        sc[bad]=np.inf
        arr.append(x);err.append(sc)
    return w,np.stack(arr),np.stack(err),sel.reset_index(drop=True)
def det(y,e):
    good=(y>0.)&np.isfinite(e+y)
    norm=np.nanmedian(np.where(good,y,np.nan),axis=1)
    a=y/norm[:,None]
    cc=uniform_filter1d(np.where(good,np.clip(a,0.,2.),0.),141,axis=1,mode='nearest')
    area=uniform_filter1d(good.astype(float),141,axis=1,mode='nearest')
    c=cc/np.maximum(area,.1)
    good&=(c>.14)&(area>.85)
    k=norm[:,None]*np.maximum(c,.1)
    f=np.where(good,y/k-1.,0.);s=np.where(good,e/k,np.inf)
    return f,s,k
def spectral_basis(a,w):
    t=np.linspace(-1.,1.,len(w))
    b=gaussian_filter1d(a,.42)
    d=np.gradient(b);g=np.gradient(d)
    B=np.c_[np.ones_like(t),t,t*t,b,b*t,d,d*t,g,np.gradient(g),np.gradient(np.gradient(g))]
    return np.linalg.qr(np.sqrt(w[:,None])*B,mode='reduced')[0]
def prepare(n,ab=None,inject=None,mask='clean',chunk=380):
    dat=loadord(n,ab)
    if dat is None:return
    w,y,e,meta=dat
    x=np.log(w)
    f,s,c=det(y,e)
    if inject is not None:
        v=orbit(meta.t)
        # Add an independently evaluated continuous template *before*
        # renormalization, using smooth continuum transfer.
        trial=temp('GJ887')(x[None,:]-v[:,None]*1000./C)
        y=y+c*(1.+trial)*(float(inject)*1e-6)
        f,s,c=det(y,e)
    scale=np.median(s,axis=1)
    assert np.isfinite(scale).all()
    wt=1./scale**2;wt/=np.mean(wt)
    valid=np.isfinite(s)&(abs(f)<1.5)
    master=np.nanmedian(np.where(valid,f,np.nan),axis=0)
    master=np.nan_to_num(master)
    if mask.startswith('emp'):
        # The first photon-noise screen removes almost all the red CCD.
        # Use the larger of formal and empirical noise per epoch and pixel.
        # This change tests an alternate noise model after seeing the first
        # blue result. Never replace the original screen silently.
        scale=np.maximum(scale,fwidth(f-master,axis=1))
        wt=1./scale**2;wt/=np.mean(wt)
        med=fwidth((f-master)*np.sqrt(wt[:,None]),axis=0)
        s=np.maximum(s,med[None,:]/np.sqrt(wt[:,None]))
    good=np.isfinite(s)&(np.abs(f-master)<7.*s+.008)
    sigma=np.sqrt(np.median(s*s*wt[:,None],axis=0))
    # Replace gross outliers (e.g. cosmic rays). Suppress regions with many
    # outliers or activity beyond the white-noise expectation.
    z=np.where(good,(f-master)/s,0.)
    reject=(good.mean(0)<(.90 if mask=='emp2' else .97))|(fwidth(z,axis=0)>2.1)|~np.isfinite(sigma)
    f=np.where(good,f,master)
    master=np.average(f,weights=wt,axis=0)
    avoid=LINES+ATM if mask in ('clean','emp','emp2') else LINES+[(6850.,7040.),(7130.,7400.),(7550.,7750.)]
    for a,b in avoid:reject|=(w>=a)&(w<=b)
    keep=~binary_dilation(reject,iterations=1 if mask=='emp2' else 3)
    weight=np.where(keep,1./np.maximum(sigma,.0025)**2,0.)
    parts=[];q=np.zeros_like(f)
    for idx in range(0,len(w),chunk):
        a=slice(idx,min(idx+chunk,len(w)))
        pw=weight[a]
        if (pw>0).sum()<70:continue
        X=spectral_basis(master[a],pw)
        q[:,a]=blockproj((f[:,a]-master[a])*np.sqrt(pw),X)
        parts.append((a,X))
    if not parts:return
    def matrix(name,v):
        # All templates are normalized at the systemic velocity of the target.
        r=np.zeros((len(v),len(x)))
        ff=temp(name)
        for a,X in parts:
            u=ff(x[None,a]-v[:,None]*1000./C)*np.sqrt(weight[a])
            r[:,a]=blockproj(u,X)
        return r
    T=matrix('GJ887',VELOCITY)
    sky=meta.berv.values-V0
    S=matrix('HD20794',sky)
    U=(matrix('HD20794',sky+1.5)-matrix('HD20794',sky-1.5))/3.
    keep=np.any(q!=0.,axis=0)
    if not keep.any():return
    Y=q[:,keep]
    S=S[:,keep];U=U[:,keep];T=T[:,keep]
    test=matrix('GJ887',orbit(meta.t))[:,keep]
    return dict(order=n,meta=meta,w=w[keep],pixels=int(keep.sum()),wt=wt,Y=Y,T=T,S=S,U=U,direct=test)
def product(T,v):
    m=np.asarray(v)-VELOCITY[0]
    j=np.floor(m).astype(int)
    assert j.min()>=0 and j.max()<len(VELOCITY)-1
    h=m-j
    return (1.-h[:,None])*T[j]+h[:,None]*T[j+1]
def modes(item,mode):
    s=item['meta'];b=s.berv.values/25.;n=len(s)
    y=np.ones((n,1))
    if mode=='bary3':return np.c_[y,b,b*b,b*b*b]
    if mode=='full':return np.c_[y,b,b*b,b*b*b,s.deck,s.air,s.width,s.sky,s.t<2400.]
    if mode=='pca3':
        Z=item['Y'];a=np.sqrt(item['wt'])
        A=Z*a[:,None]
        return np.c_[y,np.linalg.eigh(A@A.T)[1][:,::-1][:,:3]/a[:,None]]
    if mode!='base':raise ValueError(mode)
    return y
def prepmodel(item,mode,sky):
    G=temporal(item['wt'],modes(item,mode))
    Y=item['Y'];S=item['S'];U=item['U']
    A=G@Y
    if sky=='none':return G,A,None,None
    B=np.vstack([S,U]) if sky=='drift' else S
    mult=len(B)//len(Y)
    H=np.tile(G,(mult,mult))*(B@B.T)
    Hinv=pinvh(H,rtol=1.e-9)
    c=np.einsum('ij,ij->i',np.tile(A,(mult,1)),B)
    beta=Hinv@c
    res=Y-(B*beta[:,None]).reshape(mult,*Y.shape).sum(0)
    R=G@res
    Uo=np.einsum('ij,ij->i',np.tile(R,(mult,1)),B)
    assert np.max(abs(Uo))<1e-5*max(1.,np.max(abs(c)))
    return G,R,B,Hinv
def evaluate(item,mode,sky,controls=False):
    G,R,B,Q=prepmodel(item,mode,sky)
    t=item['meta'].t.values
    T=item['T']
    V=[orbit(t),orbit(t,-26.),orbit(t,-84.,1.,24.)]
    A=[product(T,v) for v in V]+[item['direct']]
    def project(X):
        q=G@X
        if B is None:return q,np.zeros(0)
        return q,np.einsum('ij,ij->i',np.tile(q,(len(B)//len(t),1)),B)
    c=np.array([np.sum(R*x) for x in A])
    grams=[project(x) for x in A]
    H=np.array([[np.sum(u*x) for x in A] for u,_ in grams])
    if B is not None:
        r=np.vstack([v for _,v in grams])
        H-=r@Q@r.T
    assert np.allclose(H,H.T,rtol=.000001,atol=1.e-5)
    expect=np.linalg.norm(A[0]-A[-1])/np.linalg.norm(A[0])
    assert expect<.05
    # Leave correction out of naive epoch errors. Save individual contributions
    # for descriptive influence tests, not independent pulls.
    contr=np.einsum('ij,ij->i',R,A[0])
    ep=item['meta'][['obs','t','berv','deck']].copy();ep['product']=contr;ep['velocity']=V[0]
    control=None
    if controls:
        # Fixed-offset and fixed-period phase trials, with the same nuisance
        # projection and normalization as the primary velocity track.
        phases=np.arange(1.,129.)/129.
        vel=np.r_[V[0][None,:],V[0][None,:]+np.r_[np.arange(-75.,-7.),np.arange(8.,76.)][:,None],
                  orbit(t[None,:],phase=phases[:,None]*2.*np.pi)]
        # Inner products only. Shift grid rounding for shifted control tracks.
        # The leading trial matches the rounded signal template.
        cols=np.rint(vel-VELOCITY[0]).astype(int)
        a=np.arange(len(t))
        M=R@T.T;Z=T@T.T
        score=np.array([M[a,j].sum() for j in cols])
        norms=np.array([np.sum(G*Z[np.ix_(j,j)]) for j in cols])
        if B is not None:
            D=B@T.T
            v=np.stack([(np.tile(G,(len(B)//len(t),1))*D[:,j]).sum(1) for j in cols])
            norms-=np.sum((v@Q)*v,axis=1)
        control=np.stack([score,norms])
    return c,H,ep,control,expect
def pack(c,H):
    est=np.linalg.solve(H[:2,:2],c[:2])*1e6
    err=np.sqrt(np.diag(np.linalg.inv(H[:2,:2])))*1e6
    stats=dict(single=c[0]/H[0,0]*1e6,sig=1e6/np.sqrt(H[0,0]),z=c[0]/np.sqrt(H[0,0]),double=est[0],
               d_sig=err[0],opposite=est[1],op_sig=err[1],eq=c[:2].sum()/H[:2,:2].sum()*1e6,
               eq_sig=1.e6/np.sqrt(H[:2,:2].sum()),one=c[2]/H[2,2]*1.e6,one_sig=1.e6/np.sqrt(H[2,2]),
               direct=c[3]/H[3,3]*1e6,direct_sig=1.e6/np.sqrt(H[3,3]))
    return stats
def run(band,inject=None,ab=None,mask='clean',quick=False):
    t0=time.monotonic()
    rows=[];total={};contrib=[];ctrl={}
    tag='_'.join(str(x) for x in [band,mask,ab,inject] if x is not None)
    for n in (range(46,55) if band=='red' else range(76,90)):
        it=prepare(n,ab,inject,mask)
        if it is None:continue
        for mode,sky in [('base','none'),('base','drift'),('bary3','drift'),('full','drift'),('pca3','drift')]:
            if quick and mode in ('full','pca3'):continue
            key=mode+'_'+sky
            ct=(mode in ['base','bary3'] and sky=='drift' and not quick)
            c,H,ep,control,rms=evaluate(it,mode,sky,ct)
            if key not in total:total[key]=[np.zeros_like(c),np.zeros_like(H),0]
            total[key][0]+=c;total[key][1]+=H;total[key][2]+=it['pixels']
            if ct:
                if key not in ctrl:ctrl[key]=np.zeros_like(control)
                ctrl[key]+=control
            ep['method']=key;ep['order']=n;contrib.append(ep)
            rows.append(dict(band=tag,method=key,order=n,pixels=it['pixels'],nobs=len(ep),interp=rms,**pack(c,H)))
        print(tag,n,it['pixels'],len(it['meta']),round(time.monotonic()-t0,2),flush=True)
    pd.DataFrame(rows).to_csv(DIR/(tag+'_orders.csv'),index=False)
    pd.concat(contrib,ignore_index=True).to_csv(DIR/(tag+'_epochs.csv'),index=False)
    t=[]
    for key,(c,H,count) in total.items():
        row=dict(band=tag,method=key,pixels=count,**pack(c,H))
        if key in ctrl:
            vals,den=ctrl[key];z=vals/np.sqrt(den)
            d=pd.DataFrame(dict(z=z,frac=vals/den*1e6,sig=1e6/np.sqrt(den)))
            d['method']=np.r_[0,np.ones(136),np.ones(128)*2].astype(int)
            d['shift']=np.r_[0.,np.arange(-75.,-7.),np.arange(8.,76.),np.arange(1.,129.)/129.]
            d.to_csv(DIR/(tag+'_'+key+'_offsets.csv'),index=False)
            row.update(z_round=z[0],off_width=fwidth(z[1:137]),off_q95=np.quantile(z[1:137],.95),
                       off_above=int((z[1:137]>=z[0]).sum()),phase_above=int((z[137:]>=z[0]).sum()),phase_width=fwidth(z[137:]))
        t.append(row)
    df=pd.DataFrame(t)
    df.to_csv(DIR/(tag+'_stats.csv'),index=False)
    print(df.iloc[:,:19].round(3).to_string(index=False),flush=True)
    return df
if __name__=='__main__':
    for s in sys.argv[1:]:
        p=s.split(':')
        run(p[0],float(p[1]) if len(p)>1 and p[1]!='none' else None,p[2] if len(p)>2 and p[2]!='all' else None,p[3] if len(p)>3 else 'clean',len(p)>1 and 'full' not in p)
