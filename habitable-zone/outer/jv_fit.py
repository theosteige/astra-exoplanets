"""Conditional GLS and signed detection controls on disjoint instrument arms."""
from jv_reduce import *
EPOCH=2459000.
PIN=9.238750015703936
POUT=38.92616596734769
ROT=(117.6,125.,140.)
PLANET=389.7
RADIO=2.018
MSTAR=.17084065677047827
def unitK(p):
    return .08946*(365.25/np.asarray(p))**(1./3.)*MSTAR**(-2./3.)
def template(t,per):
    a=(np.asarray(t)-EPOCH)*(2*np.pi/per)
    return np.column_stack([np.sin(a),np.cos(a)])
def nuisance(s,mode):
    span=np.ptp(s.t);t=(s.t-s.t.mean())/span
    a=[np.ones(len(t)),t]
    if mode=='quad':a.append(t*t)
    if mode=='constant':a=a[:1]
    known=[]if mode in ['control','constant','long']else [PLANET]
    for p in known+{'rot':[140.,70.,365.25],'p125':[125.,62.5],'p117':[117.6,58.8],'ecc':[PLANET/2.],'hpf':[RADIO],'ctrlrot':[44.1]}.get(mode,[]):
        if span>=.45*p:a.extend(template(s.t,p).T)
    if mode=='ctrlrot':a=a[:2]+list(template(s.t,44.1).T)
    if mode in ['activity','season']:
        choose={'activity':['dlw','halpha','ccf_bis','dLw','Halpha','BIS','CCFMBISV','CCFMFWHM','RV_DRIFT'],'season':['BERV','berv','TLPEH2O','AIRMASS']}[mode]
        for k in choose:
            v=s.act.get(k)
            if v is None or np.isfinite(v).sum()<.8*len(v)or np.nanstd(v)<1.e-10:continue
            a.append(np.nan_to_num((v-np.nanmean(v))/np.nanstd(v)))
    return np.column_stack(a)
def ortho(U):
    q,w,v=np.linalg.svd(U,full_matrices=False)
    return q[:,w>w[0]*1.e-8]
def arm(s,mode='primary'):
    U=nuisance(s,mode);q=ortho(U)
    r=s.y-q@(q.T@s.y)
    floor=2. if s.name in ('IR','SPIRou','ctrl')else 1.
    if mode=='fixed':j=floor
    else:j=math.sqrt(max(floor**2,scatter(r)**2-np.median(s.e**2)))
    e=np.hypot(s.e,j)
    q=ortho(U/e[:,None]);y=s.y/e
    return SimpleNamespace(s=s,t=s.t,z=y-q@(q.T@y),e=e,q=q,j=j,n=len(y),mode=mode)
def basis(a,p):
    h=(a.t[:,None]-EPOCH)*(2*np.pi/np.atleast_1d(p)[None,:])
    v=np.stack([np.sin(h),np.cos(h)],axis=-1).reshape(len(a.t),-1)/a.e[:,None]
    return v-a.q@(a.q.T@v)
def grid(ls,periods):
    v=np.vstack([basis(a,periods)for a in ls]);z=np.hstack([a.z for a in ls]);a,b=v[:,::2],v[:,1::2]
    aa=np.sum(a*a,axis=0);ab=np.sum(a*b,axis=0);bb=np.sum(b*b,axis=0)
    if np.any(aa*bb-ab**2<1.e-12):raise ValueError('singular orbital basis')
    c=a/np.sqrt(aa)
    d=(b-a*(ab/aa)[None,:])/np.sqrt(bb-ab**2/aa)
    score=np.hypot(z@c,z@d)
    return SimpleNamespace(ls=ls,c=c,d=d,z=z,sig=score,p=np.array(periods),n=len(periods))
def estimate(ls,p):
    v=np.vstack([basis(a,[p])for a in ls]);z=np.hstack([a.z for a in ls])
    c=np.linalg.inv(v.T@v);coef=c@(v.T@z);amp=np.linalg.norm(coef)
    unc=math.sqrt(coef@c@coef)/max(amp,1.e-14)
    phase=math.atan2(coef[1],coef[0])/(2*np.pi)
    return dict(P=p,Q=np.linalg.norm(v@coef),K=amp,Kerr=unc,msini=amp/unitK(p),Merr=unc/unitK(p),
                phi=phase,Ksin=coef[0],Kcos=coef[1],C11=c[0,0],C12=c[0,1],C22=c[1,1])
def vec(x):
    return np.array([x['Ksin'],x['Kcos']])
def signed(a,W):
    w=np.asarray(W)/a.e
    w=w-a.q@(a.q.T@w)
    info=w@w;se=1./np.sqrt(info);scale=(a.z@w)/info
    return dict(amplitude=scale,error=se,z=scale/se,reversed=-scale/se)
def projection(a,p,direction):
    return signed(a,template(a.t,p)@(direction/np.linalg.norm(direction)))
def ctrl_wave(t,elliptic=True):
    # Positive receding convention, true anomaly + argument of periastron = pi/2 at inferior conjunction.
    a=2*np.pi*(t-2454510.80162)/2.64388312
    if not elliptic:return -np.sin(a)
    w=np.radians(351.);e=.13827;f0=np.pi/2.-w
    E0=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(f0/2))
    M=a+E0-e*np.sin(E0);E=M.copy()
    for i in range(10):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1+e)*np.sin(E/2),np.sqrt(1-e)*np.cos(E/2))
    return np.cos(f+w)+e*np.cos(w)
def controls(s):
    all_test=[]
    for mode in ['control','ctrlrot','constant']:
        a=arm(s,mode)
        q=estimate([a],2.64388312)
        for elliptic in [True,False]:
            v=ctrl_wave(a.t,elliptic);d=signed(a,v)
            all_test.append(dict(mode=mode,elliptic=int(elliptic),n=len(a.t),Qfree=q['Q'],Kfree=q['K'],jitter=a.j,**d))
    return all_test
def recurring():
    profiles=old687();a,b=[arm(profiles[k],'control')for k in ('CARMENES','SPIRou')]
    return [dict(direction=x.s.name+'->'+y.s.name,P=p,Qtraining=q['Q'],Ktraining=q['K'],Kerrtraining=q['Kerr'],**projection(y,p,vec(q)))for x,y in ((a,b),(b,a))for p in [38.142,38.14]for q in [estimate([x],p)]]
if __name__=='__main__':
    for r in recurring():print(r['direction'],r['P'],np.round([r['Ktraining'],r['Kerrtraining'],r['Qtraining'],r['amplitude'],r['error'],r['z']],3))
