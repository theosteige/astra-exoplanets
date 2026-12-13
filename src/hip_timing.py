"""Per-transit timing likelihoods, with shape marginalisation and independent local baselines.
This diagnostic does not replace the full cadence-level transit fit.
"""
from hip_cheops_fit import *
from hip_newseg import replace
from scipy.special import logsumexp,softmax
from scipy.ndimage import gaussian_filter1d
from celerite2 import terms,GaussianProcess,driver
import time
D=OUT/'timing'
D.mkdir(exist_ok=True)
# Trial centers. Same cycle numbering as hip_phot.py, including CHEOPS b and c.
BASE={'b':(1393.080052,10.751143,.0242,.65,3.13),'c':(1398.300838,19.605170,.0244,.36,4.69),'short':(1387.257601,5.83927697,.0136,.42,3.10),'long':(4275.91435,40.753394,.0269,.36,5.99)}
def short_sample(s,field='PDCSAP_FLUX'):
    """Substitute only matching b or c windows, with q=0 and no duplicated exposures."""
    from hip_other import P
    with np.load(P/f's{s.sec:04d}_fast.npz') as h:
        t=h['TIME'];q=h['QUALITY'];cad=h['CADENCENO']
        y=h[field].astype('d');e=h[field+'_ERR'].astype('d')
    span=float(np.clip(2.9*EPH[s.label][2],.28,.62))
    use=(q==0)&np.isfinite(t+y+e)&(y>0.)&(e>0.)&(abs(t-s.ref)<span)&(~others(t,s.label))
    ids=np.flatnonzero(use)
    assert len(ids)>=48,(s.sec,s.cycle,len(ids))
    seg=np.cumsum(np.r_[0,np.diff(t[ids])>.25])
    d=EPH[s.label][2]
    ids=ids[np.isin(seg,np.unique(seg[abs(t[ids]-s.ref)<.52*d]))]
    tab=pd.DataFrame(dict(t=t[ids],y=y[ids],var=e[ids]**2,cad=cad[ids].astype('i8')))
    bins=tab.groupby((tab.cad-tab.cad.iloc[0])//6).agg(t=('t','mean'),y=('y','mean'),var=('var','sum'),n=('var','size'),cad=('cad','first'))
    bins=bins[bins.n>=3]
    x=bins.t.to_numpy()-s.ref
    z=bins.y.to_numpy()
    scale=np.median(z[abs(x)>.6*d])
    flux=(z/scale-1.)*1.e6;err=np.sqrt(bins['var'].to_numpy())/bins.n.to_numpy()/scale*1.e6
    A=np.c_[np.ones(len(x)),(x-x.mean())/span]
    r=flux-A@np.linalg.lstsq(A,flux,rcond=None)[0]
    ok=abs(r)<max(2500.,7.*mad(np.diff(flux))/np.sqrt(2.))
    assert ok.sum()>=35
    return Segment(s.sec,s.cycle,s.ref,bins.t.to_numpy()[ok],flux[ok],err[ok],A[ok],np.zeros(ok.sum(),int),bins.cad.to_numpy()[ok],z[ok],'fast_'+field,s.label)
def target_segments(lab,mode='reference'):
    ss=getseg(lab,field=('SAP_FLUX' if mode=='sap' else 'PDCSAP_FLUX'),degree=(2 if mode=='quad' else 1))
    if lab in ['b','c'] and mode in ('shortsample','shortsap'):
        ss=[short_sample(s,'SAP_FLUX' if mode=='shortsap' else 'PDCSAP_FLUX') if s.sec in (97,107,108) else s for s in ss]
    if lab in ['b','c'] and mode!='tess':
        ss.append(cheops(lab,version='V0200' if mode=='old' else 'V0300',aux=mode!='simple',order=1 if mode=='simple' else 2))
    if lab=='long' and mode!='three':
        ss=replace(ss,{'qlp':'qlp','fast':'fast','sap':'hybrid_sap'}.get(mode,'hybrid'),degree=(2 if mode=='quad' else 1))
    return sorted(ss,key=lambda s:s.ref)
def whiten(s,chrom,noise,dt):
    # Fixed auxiliary covariance. Limb darkening and b profiled via the shape grid.
    n=s.n
    white=max(mad(np.diff(s.y))/np.sqrt(2.),np.median(s.err))
    err=s.err*(white/np.median(s.err))
    amp,rho=(135.,.017) if chrom else (75.,.055)
    if s.ap.startswith('qlp'):amp,rho=300.,.2
    if noise=='white':amp=0.
    if noise=='red':amp*=1.8
    if amp:
        gp=GaussianProcess(terms.Matern32Term(sigma=amp,rho=rho))
        gp.compute(s.t-s.t[0],yerr=err)
        def W(A):
            B=A.copy(order='C')
            driver.solve_lower(gp._t,gp._c,gp._U,gp._W,B,B)
            return B/np.sqrt(gp._d)[:,None]
    else:
        def W(A):return A/err[:,None]
    A=W(s.X)
    Q=np.linalg.qr(A,mode='reduced')[0]
    def residual(Y):
        T=W(Y)
        return T-Q@(Q.T@T)
    r=residual(s.y[:,None])[:,0]
    return residual,r,white
def shape_grid(lab,mode):
    _,_,k,b,dur=BASE[lab]
    dd={'b':.21,'c':.29,'long':.38,'short':.32}[lab]
    shapes=[]
    for z in [-1,0,1]:
        bb=np.clip(b+z*(.11 if lab=='b' else .23),.04,.83)
        kk=k*(1.+(bb*bb-b*b)*.135)
        for h in np.arange(-5.,5.1):
            d=dur+h*dd/3
            shapes.append((bb,kk,d,-.5*(h/4.)**2-.22*z*z))
    return np.array(shapes)
def likelihood(s,grid,shapes,noise='reference'):
    lab=s.label;e,p,k0,b0,d0=BASE[lab]
    pred=e+s.cycle*p
    chrom=s.sec==0
    u,v=(.42,.23) if chrom else (.32,.265)
    exp=1./1440 if chrom else (1./432. if s.ap.startswith('qlp') else 1./720.)
    x=s.t-pred
    tau=x[:,None]-grid[None,:]/1440.
    # Linear interpolation on a fine batman grid avoids millions of repeated evaluations.
    tm=np.arange(0.,.38,.085/1440.)
    interp=np.abs(tau)
    res=whiten(s,chrom,noise,x);op,r,white=res
    likelihoods=[];deps=[]
    for b,k,d,lp in shapes:
        g=-transit(tm,p,k,b,d/24.,u,v,exp=exp,n=5)/(k*k*1.e6)
        h=np.interp(interp,tm,g,right=0.)
        H=op(h)
        norm=(H*H).sum(0)
        dot=-(r@H)
        # Independent scale variation: Gaussian prior centered on each nominal k^2.
        # Include a wide 18% dispersion to protect against dilution and detrending.
        mu=(k*k*1.e6)
        var=(.18*mu)**2
        c=norm+1./var;a=dot+mu/var
        lnl=.5*(a*a/c-mu**2/var-np.log(c*var))
        likelihoods.append(lnl)
        deps.append(a/c)
    vals=np.array(likelihoods)
    return vals,np.array(deps),dict(sec=s.sec,cycle=s.cycle,label=lab,ap=s.ap,tref=pred,n=len(x),white=white,inside=(abs(x)<d0/48).sum(),npre=(x<-d0/48.).sum(),npost=(x>d0/48.).sum())
def percent(x,w):
    return np.interp([.025,.16,.5,.84,.975],np.cumsum(w)-.5*w,x)
def create(lab,mode='reference',step=1.):
    ss=target_segments(lab,mode)
    grid=np.arange(-90.,90.0001,step)
    shapes=shape_grid(lab,mode)
    start=time.time()
    rows=[];L=[];A=[]
    for seg in ss:
        b,c,r=likelihood(seg,grid,shapes,mode)
        rows.append(r);L.append(b);A.append(c)
    L=np.array(L);A=np.array(A)
    weights=np.exp(-.5*(grid/30.)**2)
    # Marginalize over a common shape with loose independent timing prior.
    b=logsumexp(L+np.log(weights)[None,None,:],axis=2)
    w0=shapes[:,-1]+b.sum(0)
    mat=[]
    for j,r in enumerate(rows):
        lno=w0-b[j]
        ls=logsumexp(lno[:,None]+L[j],axis=0)-logsumexp(lno)
        dt=grid[ls.argmax()]
        relative=ls-ls.max()
        # Descriptive timing conditioned on +/-65min. Low-significance events can be multimodal.
        pr=softmax(np.where(abs(grid)<=65,relative,-np.inf))
        lo2,lo,med,hi,hi2=percent(grid,pr)
        var=pr@(grid**2)-(pr@grid)**2
        nom=ls[len(grid)//2]
        r.update(best=dt,predLL=nom,peakLL=ls.max(),dt=med,sigma=np.sqrt(var),lo=lo,hi=hi,lo95=lo2,hi95=hi2,t_obs=r['tref']+med/1440.)
        mat.append(relative)
    m=np.stack(mat)
    q=pd.DataFrame(rows);q.to_csv(D/f'{lab}_{mode}.csv',index=False)
    np.savez_compressed(D/f'{lab}_{mode}.npz',grid=grid,shapes=shapes,shape_lw=w0,events=L.astype('f4'),profile=m.astype('f4'),scales=A.astype('f4'))
    print(lab,mode,round(time.time()-start,1),'s. T14',round(softmax(w0)@shapes[:,2],4),'h, b',round(softmax(w0)@shapes[:,0],4),flush=True)
    if mode=='reference' and lab!='short':print(q[['sec','cycle','tref','best','dt','sigma','lo','hi','predLL','peakLL']].round(2).to_string(index=False),flush=True)
    return q
def get(lab,mode='reference'):
    a=pd.read_csv(D/f'{lab}_{mode}.csv')
    with np.load(D/f'{lab}_{mode}.npz') as z:return a,{k:z[k].astype(float) for k in z.files}
if __name__=='__main__':
    for spec in sys.argv[1:] or ['b','c','long','short']:
        lab,_,mode=spec.partition(':')
        create(lab,mode or 'reference')
