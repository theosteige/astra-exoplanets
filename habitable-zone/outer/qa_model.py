"""Prespecified optical GLS, infrared sensitivity, direction and activity diagnostics."""
from qa_fetch import *
from jv_fit import recurring
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import minimize_scalar
from types import SimpleNamespace
EPOCH=2459000.
TE=2458597.7
PB=11.2201
P2=37.9
P3=4.77
ACT={'SO':'BIS Halpha Sindex FWHM Contrast'.split(),'DR1':'dlw ccf_fwhm ccf_bis halpha berv nad1 nad2 drift'.split(),
     'IR':'berv airmass rv_drift_kms wfpdrift_kms ccf_fwhm ccf_cont ccf_bis tlpeh2o'.split()}
def mad(y):return 1.4826*np.median(np.abs(y-np.median(y)))
def series(obs,inst,pipe='primary'):
    a=[];bad=Counter()
    for row in obs:
        if inst=='SO':
            t=num(row['BJD'])+2400000.;y=num(row['DRV']);e=num(row['e_DRV']);g=math.floor(t)
        elif inst=='DR1':
            t=num(row['bjd']);key='rv'if pipe=='raw'else 'a_rv'
            y=num(row[key]);e=num(row['err_'+key]);g=math.floor(t)
        else:
            if row['drsobjn'].upper().replace(' ','')not in ['GL725A','GJ725A']:bad['object']+=1;continue
            if row['version']!='0.7.295':bad['version']+=1;continue
            t=num(row['bjd']);g=int(num(row['mjdmid']));e=num(row['mkt_aerv_ms'])
            y=num(row['mkt_arv_ms'])
            if pipe=='ccf':y=num(row['rv_corr_kms'])*1000.
            elif pipe=='raw':pass
            else:y+=num(row['rv_drift_kms'])*1000.
        if not np.isfinite(t+y+e)or e<=0 or abs(y)>5.e5:bad['quality']+=1;continue
        a.append(dict(t=t,y=y,e=max(e,1. if inst=='IR'else .25),group=g,act=[num(row[q])for q in ACT[inst]]))
    if not a:return None,dict(inst=inst,pipe=pipe,total=len(obs),rows=0,nights=0,excluded=json.dumps(dict(bad),sort_keys=True),rms='',mad='',err='')
    orig=np.array([v['y']for v in a]);y0=np.median(orig);cut=max(40. if inst=='IR'else 25.,5.*mad(orig))
    keep=[v for v in a if abs(v['y']-y0)<=cut]
    bad['outlier']=len(a)-len(keep);t=[];y=[];e=[];act=[]
    for night in sorted({v['group']for v in keep}):
        u=[v for v in keep if v['group']==night];ts,ys,es=np.array([[s[k]for s in u]for k in ('t','y','e')])
        weight=es**-2;w=weight/weight.sum()
        if pipe=='equal':w[:]=1./len(w)
        t.append(ts@w);y.append(ys@w)
        e.append(np.sqrt(max(1./weight.sum(),(ys-y[-1])**2@w*(w@w))+(2. if inst=='IR'else .4)**2))
        act.append([np.nanmedian(z)if np.isfinite(z).any()else np.nan for z in np.array([s['act']for s in u]).T])
    s=SimpleNamespace(name=inst,t=np.array(t),y=np.array(y)-np.median(y),err=np.array(e),act={k:x for k,x in zip(ACT[inst],np.array(act).T)})
    return s,dict(inst=inst,pipe=pipe,total=len(obs),rows=len(keep),nights=len(t),excluded=json.dumps(dict(bad),sort_keys=True),rms=np.std(y),mad=mad(s.y),err=np.median(e))
def dataset(code):
    a,c,i,q=opened(code);available={};stats=[]
    for key,items,modes in [('SO',a,['primary']),('DR1',c,['primary','raw']),('IR',i,['primary','raw','ccf','equal'])]:
        for pipe in modes:
            x,stat=series(items,key,pipe);stats.append(stat)
            if x is not None and len(x.t)>=15:available[key,pipe]=x
    if not {('SO','primary'),('DR1','primary')}<=set(available):raise ValueError('optical missing')
    return available,stats
def cut(s,pick):
    return SimpleNamespace(name=s.name,t=s.t[pick],y=s.y[pick],err=s.err[pick],act={k:x[pick]for k,x in s.act.items()})
def template(t,p):
    phase=(t-EPOCH)*(2.*np.pi/p)
    return np.column_stack([np.sin(phase),np.cos(phase)])
def design(s,mode,control=False):
    t=(s.t-s.t.mean())/np.ptp(s.t);u=[np.ones(len(t)),t]
    if mode=='quadratic':u.append(t*t)
    if mode=='constant':u=u[:1]
    periods=[]if control else [PB]
    periods+=dict(binary=[P2,P3],rot=[103.1,51.55],full=[P2,P3,103.1,51.55],year=[365.25],
                  low=[97.,48.5],high=[109.2,54.6],second=[PB/2.],residual=[OLDPEAK]).get(mode,[])
    for k in periods:u.extend(template(s.t,k).T)
    if mode=='indicators':
        for v in s.act.values():
            if np.isfinite(v).sum()>.8*len(t)and np.nanstd(v)>1.e-9:
                u.append(np.nan_to_num((v-np.nanmean(v))/np.nanstd(v)))
    return np.column_stack(u)
def whiten(a,v):return solve_triangular(a.L,v,lower=True,check_finite=False)
def model(s,mode='primary',control=False):
    u=design(s,mode,control)
    e=s.y-u@np.linalg.lstsq(u,s.y,rcond=1.e-8)[0]
    floor=1.7 if s.name=='IR'else .8
    jitter=np.sqrt(max(floor**2,mad(e)**2-np.median(s.err**2)))
    if mode=='floor':jitter=floor
    if mode=='rms':jitter=max(jitter,np.std(e))
    cov=np.diag(s.err**2+jitter**2)
    if mode.startswith('gp'):
        rotation={'gp97':97.,'gp103':103.1,'gp109':109.2,'gp_long':103.1,'gp_short':103.1}[mode]
        ell=rotation*{'gp_long':5.,'gp_short':.5}.get(mode,2.)
        dt=s.t[:,None]-s.t[None,:];phase=2*np.pi*dt/rotation
        kernel=np.exp(-.5*(dt/ell)**2)*(.50*np.cos(phase)+.30*np.cos(2*phase)+.2*np.cos(3*phase))
        cov+=.75*jitter**2*(kernel-np.eye(len(s.t)))
    a=SimpleNamespace(s=s,t=s.t,L=cholesky(cov,lower=True),j=jitter,mode=mode)
    q,w,v=np.linalg.svd(whiten(a,u),full_matrices=False);a.q=q[:,w>w[0]*1.e-8]
    a.z=resid(a,s.y)
    return a
def resid(a,v):
    y=whiten(a,v)
    return y-a.q@(a.q.T@y)
def mat(a,p):return resid(a,template(a.t,p))
def estimate(ls,p):
    v=np.vstack([mat(a,p)for a in ls]);z=np.hstack([a.z for a in ls])
    cov=np.linalg.inv(v.T@v);beta=cov@(v.T@z);hat=v@beta
    amp=np.linalg.norm(beta);err=np.sqrt(beta@cov@beta)/max(amp,1e-15);phase=np.arctan2(beta[1],beta[0])/(2*np.pi)
    return dict(period=p,Q=np.linalg.norm(hat),K=amp,Kerr=err,msini=amp/strength(p),Merr=err/strength(p),phase=phase,
                sin=beta[0],cos=beta[1],c11=cov[0,0],c12=cov[0,1],c22=cov[1,1])
def direction(r):return np.array([r['sin'],r['cos']])/r['K']
def vector(ls,p,b):
    q=np.hstack([mat(a,p)@b for a in ls]);z=np.hstack([a.z for a in ls])
    e=1./np.linalg.norm(q);value=z@q*e*e
    return dict(signed_K=value,signed_err=e,z=value/e,opposite=-value/e)
def transfer(a,others,p):
    ref=estimate(others,p);sub=estimate([a],p)
    return dict(arm=a.s.name,learn=' '.join(b.s.name for b in others),training_Q=ref['Q'],training_K=ref['K'],n=len(a.t),jitter=a.j,
                free_Q=sub['Q'],free_K=sub['K'],dphase=(sub['phase']-ref['phase']+.5)%1.-.5,**vector([a],p,direction(ref)))
def positive_control(optical,ir):
    # Published Table 3 uses T_conj. Archive Tp is retained as a separate convention check.
    c=[model(s,control=True)for s in optical]
    a=([model(ir,control=True)]if ir else [])
    signatures=[];cross=[]
    for arm in [c,c[:1],c[1:],*([a] if a else [])]:
        q=estimate(arm,PB)
        for name,ang in [('paper_conjunction',np.pi),('catalog_periastron',np.pi/2)]:
            ph=2*np.pi*(EPOCH-TE)/PB+ang
            u=vector(arm,PB,np.array([np.cos(ph),np.sin(ph)]))
            signatures.append(dict(instruments=' '.join(x.s.name for x in arm),choice=name,Q=q['Q'],K=q['K'],**u))
    for i,d in enumerate(c):cross.append(transfer(d,c[:i]+c[i+1:],PB))
    if a:cross.append(transfer(a[0],c,PB))
    return signatures,cross
