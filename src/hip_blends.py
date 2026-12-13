"""Narrow-lined, phase-locked moving-companion test in the ESPRESSO spectra of HIP 8152.
Only sensitive to lines that enter the spectrograph. All flux fractions refer to
the rectified optical band, and are not TESS-band contrast limits.
"""
from hip_specvel import *
from hip_template_data import simbad,TEMPLDIR
from scipy.ndimage import uniform_filter1d,gaussian_filter1d
from scipy.signal import correlate,correlation_lags
from scipy.interpolate import CubicSpline
from dataclasses import dataclass
import sys
BD=DV/'blends'
BD.mkdir(exist_ok=True)
PROXIES=['HD20794','HD40307','HD22496','GJ9827','GJ887','GJ699']
P=40.75339422428479
E=4275.91435228279
V0=41.45
VPIX=.499983
GRID=np.arange(-181,182)*2*VPIX
TIME=metadata().t.values
def normflux(f,e,n=401):
    good=np.isfinite(f+e)&(f>0)&(e>0)
    # Broad local continua. Dilation below removes invalid input regions.
    z=f/np.median(f[good])
    y=uniform_filter1d(np.where(good,np.clip(z,0.,6.),0.),n,mode='nearest')
    den=uniform_filter1d(good.astype(float),n,mode='nearest')
    c=y/np.maximum(den,.1)
    cont=np.maximum(c,.01)*np.median(f[good])
    ok=good&(den>.95)&(c>.015)
    return np.where(ok,f/cont-1.,0.),np.where(ok,e/cont,np.inf)
def blockproj(M,X):
    # X is a thin orthogonal basis in whitened pixel coordinates.
    return M-(M@X)@X.T
def ortho(templ,wp):
    x=np.linspace(-1.,1.,len(wp))
    u=gaussian_filter1d(templ,.68)
    d=np.gradient(u)
    T=np.column_stack([np.ones(len(x)),x,u,d,np.gradient(d)])
    B=np.sqrt(wp)[:,None]*T
    return np.linalg.qr(B,mode='reduced')[0]
@dataclass
class Prep:
    wave:np.ndarray
    timeweight:np.ndarray
    residual:np.ndarray
    pixweight:np.ndarray
    host:np.ndarray
    parts:list
    scale:np.ndarray
def preproc(precut=True,N=1024,wmin=4600.,wmax=6800.,inject=None,avoid=None):
    wave,y,err,dv=arrays()
    assert abs(dv/1e3-VPIX)<1.e-6
    b,e=np.searchsorted(wave,[wmin,wmax])
    ix=slice(b-2048,e+2048)
    f=np.zeros_like(y[:,ix]);u=f.copy()
    for n,(yy,ee) in enumerate(zip(y[:,ix],err[:,ix])):
        f[n],u[n]=normflux(yy,ee)
    if inject is not None:
        template,vv,ratio=inject
        xx=np.arange(len(wave))
        cs=CubicSpline(xx,template)
        for n,vel in enumerate(vv):
            g=cs(xx[ix]-vel/VPIX)
            f[n]=(f[n]+ratio*g)/(1.+ratio)
    s=np.median(u,axis=1)
    wt=1./s**2;wt/=wt.mean()
    master=(wt@f)/wt.sum()
    ok=(np.isfinite(u).all(0))&~inrange(wave[ix],LINES+ATM if avoid is None else avoid)
    z=(f-master)/u
    remove=(~ok)
    if precut:remove|=(fwidth(z,axis=0)>1.95)|(abs(z).max(0)>7.)
    keep=~binary_dilation(remove,iterations=5)
    var=np.median(u**2*wt[:,None],axis=0)
    wp=np.where(keep,1./np.maximum(var,.002**2),0.)
    parts=[];M=np.zeros_like(f);right=e-b+2048
    assert right+365<len(wave[ix])
    for a in range(2048,right,N):
        sec=slice(a,min(right,a+N));pr=wp[sec]
        if (pr>0).sum()<86:continue
        X=ortho(master[sec],pr)
        rw=(f[:,sec]-master[sec])*np.sqrt(pr)
        M[:,sec]=blockproj(rw,X)
        parts.append((sec,X))
    # A frozen separable noise approximation preserves the time residual subspace.
    assert np.max(abs(wt@M))<.00001
    return Prep(wave[ix],wt,M,wp,master,parts,s)
def reference(label,wave):
    with fits.open(TEMPLDIR/(label+'.fits')) as hd:
        d=hd[1].data[0];x=d['WAVE'].astype(float)
        e=d['ERR'].astype(float);e[d['QUAL']!=0]=np.inf
        f,u=normflux(d['FLUX'].astype(float),e)
        ma=simbad()
        st=ma[ma.id.str.replace(' ','')==label].iloc[0]
        vr=float(hd[0].header.get('ESO QC CCF RV',st.rvz_radvel))
        assert abs(vr-st.rvz_radvel)<1.5
        # Map to a fixed systemic velocity of +41.45 km/s using the SIMBAD or ESO zero.
        rs=np.arange(len(x));star=CubicSpline(rs,f)(rs-(V0-vr)/VPIX)
        star[np.r_[0:600,len(x)-600:len(x)]]=0.
        idx=np.searchsorted(x,wave)
        idx-=abs(x[idx-1]-wave)<abs(x[idx]-wave)
        assert np.allclose(x[idx],wave,atol=1.e-8,rtol=1.e-10)
        return star,star[idx],dict(label=label,vr_template=vr,type=st.sp_type,obs=hd[0].header.get('OBJECT'),program=hd[0].header.get('PROG_ID'))
def correlate_templates(obj,label,masked_registration=False):
    f,v,info=reference(label,obj.wave)
    use=(obj.pixweight>0) if masked_registration else np.ones(len(v),bool)
    g=correlate(obj.host*use,v,mode='same',method='fft')
    lag=correlation_lags(len(v),len(v),mode='same')*VPIX
    g[abs(lag)>45]=0.
    check=lag[np.argmax(g)]
    info.update(check_kms=check,cc=float(g.max()/np.linalg.norm(obj.host)/np.linalg.norm(v)))
    if not masked_registration:assert abs(check)<2.,info
    else:print(label,'masked host-template CCF peak offset [km/s]',round(check,2),flush=True)
    c=np.zeros((len(TIME),len(GRID)));G=np.zeros((len(GRID),len(GRID)))
    lags=np.rint(GRID/VPIX).astype(int)
    # Exact Gram across the discrete shift grid; Gram products accumulated in double.
    for part,X in obj.parts:
        idx=np.arange(part.start,part.stop)
        T=v[idx[None,:]-lags[:,None]]*np.sqrt(obj.pixweight[part][None,:])
        B=blockproj(T,X)
        c+=obj.residual[:,part]@B.T
        B=B.astype('f4')
        G+=B@B.T
    assert np.max(abs(obj.timeweight@c))<1.e-4
    info.update(pixel_count=int(sum(np.sum(obj.pixweight[p]>0) for p,_ in obj.parts)),blocks=len(obj.parts))
    return c,G,info
def trials():
    # Stellar velocity induced by a companion eclipsing it at inferior conjunction.
    # Opposite sign is included for the other member of a binary.
    ks=np.r_[np.arange(-120,-3,2),np.arange(4,121,2)]
    gamma,K,F=np.meshgrid(np.arange(-60.,61.,1.),ks,[1.,2.],indexing='ij')
    return pd.DataFrame(dict(F=F.ravel(),K=K.ravel(),gamma=gamma.ravel()))
def track(g,K,F=1.):
    return g-K*np.sin((TIME-E)*(2*np.pi/(P*F)))
def trail_grid(f):
    A=f.gamma.values[:,None];K=f.K.values[:,None];F=f.F.values[:,None]
    return track(A,K,F)
def linear_index(tr):
    x=(tr-GRID[0])/(GRID[1]-GRID[0])
    a=np.floor(x).astype('i4')
    assert a.min()>=0 and a.max()<len(GRID)-1
    return a,x-a
def design_power(G,tr,w):
    # Weighted sum of squared template differences from the exposure-averaged spectrum.
    # Use barycentric *velocities* here, not a series of shifts in the observer frame.
    n=len(w);R=w/w.sum()
    ans=[]
    for lo in range(0,len(tr),512):
        a,u=linear_index(tr[lo:lo+512])
        h=np.zeros(a.shape);avg=np.zeros(len(h))
        for i in [0,1]:
            ai=(a+i);ui=(u if i else 1.-u)
            for j in [0,1]:
                aj=a+j;uj=(u if j else 1.-u)
                h+=(ui*uj)*G[ai,aj]
                v=G[ai[:,:,None],aj[:,None,:]]
                avg+=np.einsum('li,lij,lj->l',ui*R,v,uj*w)
        ans.append(h@w-avg)
    out=np.hstack(ans)
    assert np.all(out>0)
    return out
def contributions(c,tr,w):
    # Each trial has one exposure contribution per spectrum. Centering every shifted
    # secondary spectrum about its time mean allows a sign randomization diagnostic.
    a,u=linear_index(tr);j=np.arange(len(w))[None,:]
    direct=c[j,a]*(1.-u)+c[j,a+1]*u
    # Interpolated velocity histogram for each track.
    B=np.zeros((len(a),len(GRID)))
    ix=np.arange(len(a))[:,None]
    np.add.at(B,(ix,a),w*(1.-u));np.add.at(B,(ix,a+1),w*u)
    center=(B@c.T)/w.sum()
    return (direct-center)*w
def evaluate(obj,label,seed=104193,nsign=1024):
    tic=time.monotonic()
    c,G,info=correlate_templates(obj,label)
    w=obj.timeweight
    fn=BD/f'ccf_{label}.npz';np.savez_compressed(fn,c=c,G=G,w=w,grid=GRID)
    q=trials();v=trail_grid(q)
    assert np.max(abs(v))<=180.0001
    den=design_power(G,v,w);mat=contributions(c,v,w)/np.sqrt(den)[:,None]
    q['z']=mat.sum(1);q['coeff']=q.z/np.sqrt(den)
    q['nominal']=1./np.sqrt(den)
    q['rms_trail']=np.sqrt(np.sum(mat**2,axis=1))
    q.to_parquet(BD/f'map_{label}.parquet',index=False)
    rng=np.random.default_rng(seed)
    signs=rng.choice([-1.,1.],size=(len(w),nsign))
    Q=[];diagnostics={}
    for fac in [1.,2.]:
        m=(q.F==fac).values
        z=q[m]
        sims=mat[m]@signs
        hi=sims.max(0)
        peak=z.loc[z.z.idxmax()]
        scale=fwidth(z.z.values)
        row=dict(**info,multiplier=fac,vel_K=peak.K,sys=peak.gamma,peak=peak.z,amp=peak.coeff,err=peak.nominal,scale=scale,
                 floor=z.z.min(),med_sens=z.nominal.median(),n=nsign,beat=int((hi>=peak.z).sum()),smax95=np.quantile(hi,.95),smax99=np.quantile(hi,.99))
        Q.append(row)
        diagnostics[str(int(fac))]=hi
        print(label,fac,'zmax',round(peak.z,3),'K',peak.K,'sys',peak.gamma,'scatter',round(scale,3),'beat',row['beat'],'threshold95',round(row['smax95'],3),'sigma_ppm',round(z.nominal.median()*1e6,1),'sec',round(time.monotonic()-tic,1),flush=True)
    np.savez_compressed(BD/f'signs_{label}.npz',**diagnostics)
    pd.DataFrame(Q).to_csv(BD/f'summary_{label}.csv',index=False)
def aggregate():
    t=pd.concat([pd.read_csv(p) for p in sorted(BD.glob('summary_*.csv'))],ignore_index=True)
    t.to_csv(DV/'moving_spectra.csv',index=False)
    v=[np.load(f) for f in sorted(BD.glob('signs_*.npz'))]
    s=np.max([q[k] for q in v for k in ('1','2')],axis=0)
    np.savetxt(BD/'maximum_calibration.txt',s)
    print('all max',t.peak.max(),'sign maximums above',int(np.sum(s>=t.peak.max())),len(s),'thresholds',np.quantile(s,[.95,.99]),flush=True)
def run(tags):
    prep=None
    for label in tags:
        if label=='summary':continue
        if prep is None:prep=preproc()
        evaluate(prep,label)
    aggregate()
if __name__=='__main__':run(sys.argv[1:] or PROXIES)

