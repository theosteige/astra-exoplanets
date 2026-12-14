"""Optical and HPF nightly reductions and exact giant-orbit templates. D-only."""
from xm_release import *
from scipy.linalg import solve_triangular,cholesky
from scipy.optimize import least_squares,minimize_scalar
from types import SimpleNamespace as Bag
EPOCH=2459000.
O={G12:12.761418,G35:203.109,G97:2965.,L31:3.71778}
ACT={'HN':['Ha'],'C':['Ha'],'VIS':['dlw','ccf_fwhm','ccf_bis','halpha','berv','nad1','nad2','drift'],'HPF':['dLW','CRX','IRT1','IRT2','IRT3']}
SIG={'HN':.65,'C':.8,'VIS':1.,'HPF':2.}
MSTAR={v['hostname']:num(v['st_mass'])for v in read(XM/'priority.csv')}
PB={v['hostname']:(num(v['pin']),num(v['pout']))for v in read(XM/'priority.csv')}
def mad(y):return 1.4826*np.median(np.abs(y-np.median(y)))
def tp_from_tc(tc,p,e,omega):
    nu=np.pi/2-np.deg2rad(omega)
    E=2*np.arctan2(np.sqrt(1.-e)*np.sin(nu/2.),np.sqrt(1.+e)*np.cos(nu/2.))
    return tc-p*(E-e*np.sin(E))/(2*np.pi)
def basis(t,p):
    phase=(np.asarray(t)-EPOCH)*(2*np.pi/p)
    return np.column_stack((np.sin(phase),np.cos(phase)))
def orbit(t,p,tp,e,omega):
    M=((np.asarray(t)-tp)/p+.5)%1.*(2*np.pi)-np.pi
    E=M.copy()
    for _ in range(12):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    nu=2*np.arctan2(np.sqrt(1.+e)*np.sin(E/2.),np.sqrt(1.-e)*np.cos(E/2.))
    w=np.deg2rad(omega)
    return np.cos(nu+w)+e*np.cos(w)
def signature(k,t):
    if k==G12:return -np.sin(2*np.pi*(t-2460033.16351)/O[G12])
    if k==L31:return orbit(t,O[k],2458874.02,.076,82.)
    if k==G35:return orbit(t,203.590,2457745.65,.4356,125.49)
    if k==G97:return orbit(t,2965.,tp_from_tc(2459362.,2965.,.218,99.),.218,99.)
    raise ValueError(k)
def segment(k,name,data,pipe='primary'):
    temp=[];bad=Counter();n=0
    for row in data:
        n+=1
        if name=='VIS':
            t=num(row['bjd']);r='rv'if pipe=='alternate'else'a_rv'
            y=num(row[r]);s=num(row['err_'+r])
        else:
            t=num(row['BJD']);y=num(row['RV']);s=num(row['e_RV'])
            if name in ['HN','C']and pipe=='author'and row['RVout'].strip().lower()not in ('0','false','n','no','','-'):
                bad['published']+=1;continue
        if not np.isfinite(t+y+s)or s<=0 or abs(y)>2e6:bad['quality']+=1;continue
        temp.append((t,y,max(.10,s),[num(row[c])for c in ACT[name]]))
    if len(temp)<10:return None,dict(host=k,arm=name,reduction=pipe,total=n,kept=0,nights=0,median_err='',mad='',rms='',bad=json.dumps(bad))
    ys=np.array([r[1]for r in temp]);center=np.median(ys)
    cutoff=max(7.*mad(ys),35. if name!='HPF'else 80.,200. if k==G35 else 0.)
    rows=defaultdict(list)
    for t,y,s,proxies in temp:
        if abs(y-center)>cutoff and pipe!='untrimmed':bad['gross']+=1;continue
        rows[int(np.floor(t-(.25 if name=='HPF'else 0.)))].append((t,y-center,s,proxies))
    t=[];y=[];e=[];act=[]
    for i in sorted(rows):
        b=rows[i];v,z,err=[np.array([q[j]for q in b])for j in range(3)]
        w=err**-2;h=w/w.sum()
        t.append(v@h);y.append(z@h);e.append(np.sqrt(max(1./w.sum(),(z-z@h)**2@h*(h@h))+(.5*SIG[name])**2))
        act.append([np.nanmedian(x)if np.isfinite(x).any()else np.nan for x in np.asarray([f[-1]for f in b]).T])
    a=np.asarray(act)
    s=Bag(host=k,name=name,t=np.asarray(t),y=np.asarray(y),err=np.asarray(e),act={v:a[:,i]for i,v in enumerate(ACT[name])})
    return s,dict(host=k,arm=name,reduction=pipe,total=n,kept=sum(len(b)for b in rows.values()),nights=len(t),median_err=np.median(e),mad=mad(s.y),rms=np.std(y),bad=json.dumps(bad,sort_keys=True))
def samples(obs):
    result={};quality=[]
    for k in LIVE:
        for pipe in ['primary','alternate','untrimmed','author']:
            arms={}
            if k==G12:
                arms['HN']=[r for r in obs['g12o']if r['Inst']==('HARPSN_sBART'if pipe=='alternate'else'HARPSN_DRS')]
                arms['C']=[r for r in obs['g12o']if r['Inst']=='CARMENES']
            elif k==L31:
                aux={(r['recno'],r['BJD']):r for r in obs['l3154i']}
                arms['HPF']=[dict(r,**aux[r['recno'],r['BJD']])for r in obs['l3154']]
            else:arms['VIS']=[r for r in obs['dr1']if r['object']==CAR[k]]
            q=[]
            for name,data in arms.items():
                s,d=segment(k,name,data,pipe);quality.append(d)
                if s is not None:q.append(s)
            result[k,pipe]=q
    return result,quality
def giant(s):
    t=s.t;y=s.y
    init=[203.109,tp_from_tc(2457739.51,203.109,.4279,126.8),.4279,126.8,71.28]
    z=np.column_stack([np.ones(len(t)),(t-t.mean())/np.ptp(t),basis(t,2354.)])
    w=1./np.hypot(s.err,4.)
    def res(theta):
        p,tp,e,omega,amp=theta
        y0=w*(y-amp*orbit(t,p,tp,e,omega))
        b=w[:,None]*z
        return y0-b@np.linalg.lstsq(b,y0,rcond=1.e-8)[0]
    best=least_squares(res,init,bounds=([201.,2457710.,.15,72.,40.],[205.5,2457775.,.68,181.,105.]),
            x_scale=[.5,3.,.04,3.,4.],loss='soft_l1',f_scale=2.,xtol=1.e-11,ftol=1.e-11,gtol=1.e-11)
    if not best.success:raise ValueError('giant convergence')
    return best.x
def orbitbasis(t,k,theta,mode):
    if k==G35:
        if mode=='sine8':
            return np.column_stack([basis(t,203.109/j)for j in range(1,9)]+[basis(t,2354.)])
        p,tp,e,w,amp=theta
        if mode=='literature':p,tp,e,w=203.109,tp_from_tc(2457739.51,203.109,.4279,126.8),.4279,126.8
        if mode=='earlier':p,tp,e,w=203.590,2457745.65,.4356,125.49
        elements=np.array([p,tp,e,w])
        fields=[orbit(t,*elements)]
        for j,h in enumerate([1.e-4,.001,1.e-5,.001]):
            u=elements.copy();u[j]+=h
            v=elements.copy();v[j]-=h
            fields.append((orbit(t,*u)-orbit(t,*v))/(2*h))
        if mode=='outer_e':
            fields.extend([orbit(t,2354.,tp_from_tc(2457339.,2354.,.089,50.),.089,50.),*basis(t,2354.).T])
        elif mode=='old_outer':fields.extend(basis(t,1599.6).T)
        elif mode=='poly_outer':
            u=(t-t.mean())/np.ptp(t);fields.extend([u*u,u**3])
        else:
            fields.extend(basis(t,2354.).T)
            if mode in ('harmonic','deep'):fields.extend(basis(t,1177.).T)
        return np.column_stack(fields)
    if k==G97:
        if mode=='poly_outer':
            v=(t-t.mean())/np.ptp(t)
            return np.column_stack((v**2,v**3))
        if mode=='literature':
            return np.column_stack((signature(k,t),basis(t,O[k])))
        return np.column_stack([basis(t,O[k]),basis(t,O[k]/2.)])
    periods=[O[k]]
    if k==G12 and mode!='no9':periods.append(9.647849)
    if mode in ('harmonic','deep'):periods.extend([O[k]/2.])
    return np.column_stack([basis(t,p)for p in periods])
def design(s,theta,mode,controller=False):
    k=s.host;u=(s.t-s.t.mean())/np.ptp(s.t);fields=[np.ones(len(u))]
    if mode!='constant'and not(controller and k==G97):fields.append(u)
    if controller:
        if k==G12:fields.extend(basis(s.t,9.647849).T)
        if k==G35:fields.extend(basis(s.t,2354.).T)
    else:fields.extend(orbitbasis(s.t,k,theta,mode).T)
    if mode=='quad':fields.append(u*u)
    if mode in ('rotation','rotlo','rothi','deep'):
        p=ROT[k]*{'rotlo':.92,'rothi':1.08}.get(mode,1.)
        for j in [1,2]:fields.extend(basis(s.t,p/j).T)
    if mode in ('annual','deep'):fields.extend(basis(s.t,365.25).T)
    if mode in ('activity','deep'):
        for name,v in s.act.items():
            if np.isfinite(v).mean()<.8 or not np.nanstd(v)>1.e-12:continue
            fields.append(np.clip(np.nan_to_num((v-np.nanmedian(v))/np.nanstd(v)),-6.,6.))
    return np.column_stack(fields)
def chop(s,idx):
    return Bag(host=s.host,name=s.name,t=s.t[idx],y=s.y[idx],err=s.err[idx],act={k:v[idx]for k,v in s.act.items()})
def white(a,v):return solve_triangular(a.L,v,lower=True,check_finite=False)
def project(a,v):
    z=white(a,v)
    return z-a.q@(a.q.T@z)
def model(s,theta,mode='primary',controller=False,proxy=False):
    t=s.t;u=design(s,theta,mode,controller)
    res=s.y-u@np.linalg.lstsq(u,s.y,rcond=1.e-8)[0]
    if controller:
        w=np.column_stack((u,signature(s.host,t)))
        res=s.y-w@np.linalg.lstsq(w,s.y,rcond=1.e-8)[0]
    floor=.4 if proxy else SIG[s.name]
    j=np.sqrt(max(floor**2,mad(res)**2-np.median(s.err**2)))
    if mode=='rms':j=max(j,np.std(res))
    if mode=='floor':j=floor
    cov=np.diag(s.err**2+j**2)
    if mode.startswith('gp'):
        p=ROT[s.host]*{'gp_low':.93,'gp_high':1.07}.get(mode,1.)
        ell=p*{'gp_short':.5,'gp_long':5.}.get(mode,2.)
        dt=t[:,None]-t[None,:];phase=2*np.pi*dt/p
        ker=np.exp(-.5*(dt/ell)**2)*(.48*np.cos(phase)+.30*np.cos(2*phase)+.15*np.cos(3*phase)+.07*np.cos(4*phase))
        cov+=.75*j*j*(ker-np.eye(len(t)))
    a=Bag(t=t,s=s,L=cholesky(cov,lower=True),j=j,mode=mode)
    q,r,_=np.linalg.svd(white(a,u),full_matrices=False);a.q=q[:,r>r[0]*1.e-8];a.z=project(a,s.y)
    return a
def score(L,p):
    H=np.vstack([project(a,basis(a.t,p))for a in L]);z=np.hstack([a.z for a in L])
    cov=np.linalg.inv(H.T@H);b=cov@(H.T@z);A=np.linalg.norm(b);err=np.sqrt(b@cov@b)/max(A,1.e-10);unit=K(1.,p,MSTAR[L[0].s.host])
    return dict(P=p,Q=np.linalg.norm(H@b),K=A,eK=err,msini=A/unit,eM=err/unit,phase=np.arctan2(b[1],b[0])/(2*np.pi),
                sin=b[0],cos=b[1],c11=cov[0,0],c12=cov[0,1],c22=cov[1,1])
def signed(L,fn):
    w=np.hstack([project(a,fn(a.t))for a in L]);y=np.hstack([a.z for a in L])
    err=1./np.linalg.norm(w);b=w@y*err**2
    return dict(signedK=b,err=err,z=b/err,opposite=-b/err)
def phase(L,best):
    return signed(L,lambda t:basis(t,best['P'])@np.array([best['sin'],best['cos']])/best['K'])
