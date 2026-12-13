"""Conditional local ephemeris around selected TESS clocks.

No transit validation or global probability claim. The model allows a per-visit
polynomial, a discrete mixture of white and Matérn-3/2 covariances, a common
trapezoid and a strictly linear clock. Only discovery epochs enter the fit.
"""
from get_lc import *
from find import mad,delta
from scipy.linalg import cho_factor,cho_solve
from scipy.special import logsumexp,softmax
from scipy.stats import qmc
import datetime
REPORT=Path(__file__).resolve().parents[1]/'reports'
NATIVE=Path('native')
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def native(tic,m,train):
    s=m['SECTOR']
    assert s in train and tic==m['TICID']
    local=NATIVE/f'{tic}_{s}.npz'
    if local.exists():
        with np.load(local) as z:
            assert z['digest'].item()==m['sha256']
            return {k:z[k]for k in z.files if k!='digest'}
    a,h=read(tic,s,m['filename'],extra=('PDCSAP_FLUX_ERR','SAP_FLUX_ERR','SAP_BKG','MOM_CENTR1','MOM_CENTR2','POS_CORR1','POS_CORR2'),expected=m['sha256'])
    b=io.BytesIO();np.savez_compressed(b,digest=h['sha256'],**a)
    local.parent.mkdir(parents=True,exist_ok=True);save(local,b.getvalue())
    return a
def blocks(t,f,e,n,center,tau,cadence,degree=1,short=False):
    # Inputs in days. tau is the provisional transit duration. Never clip on central depth.
    o=np.argsort(t);x=(t[o]-center)/tau;y=f[o];sig=e[o];n=n[o]
    K=(abs(x)<(2.3 if short else 3.1))&np.isfinite(y)&(y>0)&np.isfinite(sig)&(sig>0)
    x=x[K];y=y[K];sig=sig[K];n=n[K]
    if len(x)<9 or min(sum(x<-.69),sum(x>.69))<3 or sum(n[abs(x)<.50])*cadence/tau<.23:return
    scale=1.e6/np.median(y);y=y*scale-1.e6;sig=sig*scale
    diff=(np.abs(x[:-1])>.72)&(np.abs(x[1:])>.72)&(np.diff(x)<cadence*1.6/tau)
    if sum(diff)<10:diff=np.diff(x)<cadence*1.6/tau
    if sum(diff)<4:return
    wn=max(10.,np.median(sig),mad(np.diff(y)[diff])/np.sqrt(2.))
    sig=np.maximum(sig,wn)
    # Aggregate only for likelihood speed. Approximate integration time per bin.
    mult=max(1,min(5,int(round(tau/(cadence*15.)))))
    ix=np.floor(x*tau/cadence/mult).astype(int);ix-=ix.min()
    w=1/sig**2
    sw=np.bincount(ix,weights=w);good=sw>0
    def mean(v):return np.bincount(ix,weights=w*v)[good]/sw[good]
    ex=np.bincount(ix,weights=n)[good]*cadence
    x,y,err=mean(x),mean(y),1/np.sqrt(sw[good])
    if len(x)<8:return
    bas=np.vander(x,degree+1,increasing=True)
    dx=abs(x[None,:]-x[:,None]);mats=[]
    out=np.abs(x)<1.6+ex/tau
    # Amplitudes are specified relative to the inferred uncertainty of one bin.
    for amp,ratio in [(0.,1.),(.22,.4),(.45,.35),(.45,1.25),(.85,.45),(1.5,1.3)]:
        v=np.sqrt(3)*dx/ratio
        C=(amp*np.median(err))**2*(1+v)*np.exp(-v)+np.diag(err**2)
        chol=cho_factor(C,check_finite=False);V=cho_solve(chol,np.eye(len(x)),check_finite=False)
        A=bas.T@V@bas
        Q=V-V@bas@np.linalg.solve(A,bas.T@V)
        ls=-.5*(y@Q@y+2*np.log(np.diag(chol[0])).sum()+np.linalg.slogdet(A)[1])
        mats.append((Q[np.ix_(out,out)],(Q@y)[out],ls))
    return dict(x=x[out]*tau,exp=ex[out],mats=mats,white=wn,n=int(sum(K)),n_bin=len(x),coverage=float(min(1.,ex[abs(x)<.5].sum()/tau)))
def prep(tic,events,tr,channel='pdc',order=1,short=False):
    p=events['period'];b=events['btjd'];tau=events['hours']/24
    obs=[]
    for m,*_ in unpack(tic):
        data=native(tic,m,tr)
        t=data['TIME'];cad=m['TIMEDEL']
        k='PDCSAP_FLUX'if channel=='pdc'else'SAP_FLUX'
        f=data[k].astype(float);e=data[k+'_ERR'].astype(float);n=np.ones_like(t)
        q=np.isfinite(t)&(data['QUALITY']==0)&np.isfinite(f)&np.isfinite(e)
        if not sum(q):continue
        st=float(t[q].min());en=float(t[q].max())
        for j in range(int(np.ceil((st-b-tau*.6)/p)),int(np.floor((en-b+tau*.6)/p))+1):
            tc=b+j*p;mask=q&(abs(t-tc)<tau*3.25)
            if not sum(mask):continue
            z=blocks(t[mask],f[mask],e[mask],n[mask],tc,tau,cad,order,short)
            if z:
                z.update(cycle=j,tc=tc,sec=int(m['SECTOR']),kind=channel,sha256=m['sha256'],url=m['url'])
                obs.append(z)
    return obs
def qtile(v,w):
    o=np.argsort(v)
    return np.interp([.025,.16,.50,.84,.975],np.cumsum(w[o]),v[o]).tolist()
def model(x,exp,d,i):
    return sum(np.clip((.5*d-np.abs(x+exp*j))/(d*i),0.,1.) for j in (-.4,-.2,0.,.2,.4))*.2
def loglike(samples,slot):
    n=slot['cycle'];shape=model(slot['x'][None,:]-(samples[:,0]+n*samples[:,1]-slot['tc'])[:,None],slot['exp'][None,:],samples[:,2:3]/24.,samples[:,3:4])
    pred=shape*samples[:,4:5]
    ls=[];zero=[]
    for Q,v,l0 in slot['mats']:
        ls.append(l0-pred@v-.5*np.sum((pred@Q)*pred,axis=1));zero.append(l0)
    return logsumexp(ls,axis=0)-logsumexp(zero)
def fit(seed,slots,code,power=15):
    if len(slots)<2:return None,None
    lo=min(t['cycle']for t in slots);hi=max(t['cycle']for t in slots)
    if hi<=lo:return None,None
    q=qmc.Sobol(5,seed=int(code),scramble=True).random_base2(power)
    d=seed['hours'];b,p=seed['btjd'],seed['period']
    a=(q[:,0]-.5)*d*.84/24
    z=(q[:,1]-.5)*d*.84/24
    dp=(z-a)/(hi-lo)
    samples=np.column_stack((b+a-dp*lo,p+dp,d*(.53+q[:,2]*.93),.045+.28*q[:,3],seed['sign']*seed['depth_ppm']*(.035+q[:,4]*2.05)))
    ll=[]
    for j in range(0,len(q),1024):
        ll.append(np.array([loglike(samples[j:j+1024],slot)for slot in slots]).T)
    L=np.vstack(ll);ls=L.sum(axis=1);wt=softmax(ls)
    i=int(np.argmax(ls));names='btjd period hours ingress depth_ppm'.split()
    qtile1={key:qtile(samples[:,j],wt)for j,key in enumerate(names)}
    result=dict(draws=len(q),ess=float(1./(wt@wt)),peak_lnL=float(ls[i]),local_log_mean_ratio=float(logsumexp(ls)-np.log(len(q))),lnL_at_best=L[i].tolist(),best=samples[i].tolist(),summary=qtile1,visits=[{k:v for k,v in slot.items()if k not in ['mats','x','exp']}for slot in slots])
    ids=np.searchsorted(np.cumsum(wt),(np.arange(2048)+.5)/2048.)
    draws=pd.DataFrame(samples[ids],columns=names)
    return result,draws
def run(folder,tics):
    p=REPORT/folder/'triggers.json'
    assert sha(p)==p.with_suffix('.sha256').read_text().split()[0]
    v=json.loads(p.read_text())
    for k,h in v['design'].items():assert sha(Path(k))==h
    tr={a['tic']:a for a in v['trials']}
    for tic in tics:
        trial=tr[tic];sec=trial['two_minute_discovery']
        assert set(sec)=={m['SECTOR']for m,*_ in unpack(tic)}
        assert hashfile(path(tic))==trial['bundle_digest']
        out=p.parent/str(tic);out.mkdir(exist_ok=True,parents=True)
        for mode,ch,order,short,power in [('primary','pdc',1,False,16),('sap','sap',1,False,14),('narrow','pdc',2,True,14)]:
            seed=trial['selected'];slots=prep(tic,seed,sec,ch,order,short)
            result,post=fit(seed,slots,tic,power)
            if result is None:print(tic,mode,'insufficient',flush=True);continue
            result['data']=mode
            (out/(mode+'.json')).write_text(json.dumps(result,indent=2)+'\n')
            if mode=='primary':post.to_csv(out/'draws.csv',index=False)
            print(tic,mode,'visits',len(slots),'ess',round(result['ess'],1),'conditional lnL',round(result['local_log_mean_ratio'],2),'max',round(result['peak_lnL'],2),'params',[round(a[2],6)for a in result['summary'].values()],'individual',np.round(result['lnL_at_best'],2),flush=True)
hashfile=sha
if __name__=='__main__':run(sys.argv[1],list(map(int,sys.argv[2:])))
