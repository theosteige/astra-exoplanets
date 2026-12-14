"""Conditional timing forecast and predeclared tests. No archive access."""
from photometry import *
from collections import defaultdict
from scipy.special import log_ndtr,logsumexp
from scipy.stats import qmc
import ctypes
testlib=ctypes.CDLL(str(Path('test_grid.so').resolve()))
testlib.phgrid.argtypes=lib.phgrid.argtypes;testlib.phgrid.restype=None
def testphases(arrays,epochs,p,d,ing,sgn):
    t,y,end,pars=arrays;ep=np.ascontiguousarray(epochs,dtype='d')
    out=np.zeros((len(ep),3))
    assert p>8*d/24 and 0<ing<=.5
    testlib.phgrid(t.ctypes.data,y.ctypes.data,len(end),end.ctypes.data,pars.ctypes.data,len(ep),ep.ctypes.data,p,d,ing,sgn,out.ctypes.data)
    return out
def distribution(raw,ep,p,d,rad,sgn=1):
    """Conditional on a single trained mode. No search over alternatives here."""
    w=window(raw,ep,p,d,sgn)
    assert w is not None and len(w.labels)>=2
    m,v=measure(raw,ep,p,d,.10,sgn)
    edge=4.*d/24.
    ref=testphases(packed(raw),ep+np.linspace(edge,p-edge,1024),p,d,.10,sgn)
    keep=(ref[:,1]>0)&(ref[:,2]>=2)
    ref=ref[keep,0]/np.sqrt(ref[keep,1])
    scale=max(1.20,float(mad(ref))if len(ref)>=20 else 1.,sqrt(max(0.,m['chi'])))
    tau=(2.5*.0091577/rad)**2
    tgrid=np.linspace(-.6,.6,49)*d;drgrid=np.linspace(-1.2,1.2,65)*d
    center,drift=[x.ravel()for x in np.meshgrid(tgrid,drgrid,indexing='ij')]
    samples=np.column_stack([center,drift,np.full(len(center),d),np.full(len(center),.10)])
    A,B=calc(w,samples).T/scale**2
    prec=B+tau**(-2)
    z=A/np.sqrt(prec);logw=.5*z*z+log_ndtr(z)-.5*np.log(prec)
    prob=np.exp(logw-logsumexp(logw));assert np.isclose(prob.sum(),1.)
    # Epoch and period refer to the original unshifted integer indexing.
    epoch=ep+(center-w.mid*drift/w.span)/24.
    period=p+drift/(24*w.span)
    u=qmc.Sobol(d=1,scramble=True,seed=19770522).random_base2(6).ravel()
    ids,count=np.unique(np.searchsorted(np.cumsum(prob),u),return_counts=True)
    draws=[dict(epoch=epoch[j],period=period[j],count=int(n))for j,n in zip(ids,count)]
    pair=np.vstack([epoch,period]);mu=pair@prob;v=pair-mu[:,None]
    cov=(v*prob)@v.T
    out=dict(period=p,epoch=ep,dur=d,ing=.10,sign=sgn,draws=draws,mu=mu.tolist(),cov_days2=cov.tolist(),phase_scatter=float(mad(ref))if len(ref)>=20 else None,
             train_events=m,noise_scale=scale,depth_scale=tau,span=float(w.span),mid=int(w.mid),edge_mass=float(prob[(abs(center)>=.59*d)|(abs(drift)>=1.18*d)].sum()))
    return out,np.column_stack([epoch,period,prob])
def predictions(clock,lo=2730.,hi=4520.):
    ep=clock['epoch'];p=clock['period'];sig=clock['cov_days2'];d=clock['dur']
    out=[]
    for n in range(math.floor((lo-ep)/p),math.ceil((hi-ep)/p)+1):
        window=np.array([x['epoch']+n*x['period']for x in clock['draws']])
        vals=np.repeat(window,[x['count']for x in clock['draws']])
        sd=sqrt(max(0.,np.array([1.,n])@np.array(sig)@np.array([1.,n])))
        out.append(dict(cycle=n,btjd=ep+n*p,q05_q50_q95=np.quantile(vals,[.05,.5,.95]).tolist(),sigma_minutes=sd*1440.,sigma_durations=sd*24./d))
    return out
def point(raw,model,nphase=2048):
    import photometry
    old=photometry.phases
    try:
        photometry.phases=testphases
        return photometry.fixed(raw,model['epoch'],model['period'],model['dur'],ing=.10,sgn=model['sign'],nphase=nphase)
    finally:photometry.phases=old
def marginalized(raw,clock,nphase=2048):
    p,d,ing,sgn=[clock[k]for k in ['period','dur','ing','sign']]
    edge=4*d/(24*p)
    frac=np.r_[0.,np.linspace(edge,1-edge,nphase)]
    arr=packed(raw);score=np.zeros(len(frac));mass=np.zeros(len(frac))
    contrib=defaultdict(float);bysec=defaultdict(float)
    assert sum(x['count']for x in clock['draws'])==64
    for q in clock['draws']:
        ep=q['epoch'];per=q['period'];wt=q['count']/64.
        a,b,n=testphases(arr,ep+frac*per,per,d,ing,sgn).T
        ok=(b>0)&(n>=2);add=np.zeros(len(frac))
        add[ok]=wt*a[ok]/np.sqrt(b[ok])
        score+=add;mass[ok]+=wt
        if not ok[0]:continue
        m,v=measure(raw,ep,per,d,ing,sgn)
        assert abs(wt*m['z']-add[0])<1e-7
        for row in v:
            gain=wt*row[5]/sqrt(b[0])
            contrib[int(row[1])]+=gain;bysec[int(row[0])]+=gain
    assert abs(score[0]-sum(contrib.values()))<1.e-5
    off=score[1:][mass[1:]>=.75];N=len(off)
    out=dict(mass=mass[0],nphase=N,events=dict(contrib),sectors=dict(bysec),z=score[0],passed=False)
    if not N or mass[0]<.75:
        out['reason']='inadequate coverage'
        return out
    scale=max(1.,float(mad(off)));z=score[0]/scale
    pos=(1+int((off>=score[0]).sum()))/(N+1)
    inverse=(1+int((-off>=score[0]).sum()))/(N+1)
    drop_cycle=(score[0]-max(contrib.values(),default=0.))/scale
    drop_sec=(score[0]-max(bysec.values(),default=0.))/scale
    multi=sum(z>0 for z in contrib.values())>=2 and sum(z>0 for z in bysec.values())>=2
    passed=N>=512 and z>=5. and pos<.002 and -min(off)<score[0]and min(drop_cycle,drop_sec)>=2.5 and multi
    out.update(phase_mad=scale,adjusted=z,phase_p=pos,phase_inv=inverse,off_max=max(off),off_min=min(off),adjdrop=drop_cycle,adjsec=drop_sec,passed=bool(passed))
    return out
