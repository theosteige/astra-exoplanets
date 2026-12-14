"""Preassigned model for discovery-only RV time series, with signed timing controls."""
from hx_select import *
from co_model import signal,project,grid,build,REF,point,signed,medscatter
from types import SimpleNamespace as NS
from scipy.linalg import cholesky,solve_triangular
from scipy.optimize import minimize_scalar
from co_search import localpeaks,wild
from scipy.stats import f as fstat
YEAR=365.2568983
VAR=['S','Ha','HK','CRX','dLW','BIS','FWHM','Contrast','BERV','NZP','NaD1','NaD2']
ROT2={ID1:20.70,ID2:37.}
B0={ID1:2455983.704210,ID2:2458392.294200}
MODES=['main','basic','rotation','bothrot','annual','quadratic','noactiv','rich','colored','native','drs','strict','tight','loose','offset','seasonal']
def to_num(z,k):
    y=num(z.get(k))
    return y if np.isfinite(y)and abs(y)<1e9 else np.nan
def collect(data,key,mode='main'):
    src=[]
    for bank,a in data.items():
        for j,r in enumerate(a):
            if r['id']!=key:continue
            if bank=='new25':
                inst='HIRES';t=num(r['BJD']);uid=r['recno']
                vel,err=('RV','e_RV')if mode=='native'else ('RVcor','e_RVcor')
                activity=dict(S='S-value',Ha='H-alpha',HK='RHKp',NZP='CorV');flag=r.get('RVflag');group=inst
                if mode=='offset':group+=('-before'if t<2457200. else'-after')
                priority=0
            elif bank=='rvbank':
                inst='HARPS';t=num(r['BJD']);uid=r['recno']
                vel='DRVmlc'if mode=='native'else('RVdrsnzp'if mode=='drs'else'DRVmlcnzp');err='e_'+vel
                activity=dict(Ha='Halpha',NZP='NZPmlc',FWHM='FWHMDRS',**{k:k for k in ('CRX','dLW','NaD1','NaD2','BERV','BIS','Contrast')});group=inst;priority=0;flag=r.get('Flag')
            elif bank=='daceB':
                inst='ESPRESSO';t=num(r['rjd'])+2400000.;uid=r['spectrum_id']
                vel,err='rv','rv_err';group=r['instrument_name']
                activity=dict(S='spectro_smw',Ha='spectro_halpha',HK='spectro_rhk',FWHM='ccf_fwhm',BIS='ccf_bispan',Contrast='ccf_contrast',BERV='cal_berv')
                file=r['source_product_file_rootname'];flag=r.get('drs_qc')
                priority=next((k for k,end in enumerate(['_POSTDRS_A.fits','_POSTDRS_TELL_CORR_A.fits','_POSTDRS_SKYSUB_A.fits'])if file.endswith(end)),3)
            else:raise ValueError('instrument')
            src.append(dict(inst=inst,t=t,uid=uid,group=group,y=num(r[vel]),err=num(r[err]),priority=priority,flag=flag,values=[to_num(r,activity.get(n))for n in VAR]))
    ordered=sorted(src,key=lambda r:(r['priority'],r['err']if r['err']>0. else np.inf));unique={}
    for x in ordered:
        if not np.isfinite(x['y']+x['err'])or x['err']<=0:continue
        unique.setdefault((x['inst'],x['uid']),x)
    rows=list(unique.values());info=[];nightly=[]
    for group in sorted({x['group']for x in src}):
        z=[r for r in rows if r['group']==group];inst=next(x['inst']for x in src if x['group']==group)
        raw_n=sum(x['group']==group for x in src);scale=1.
        if z:
            e0=np.median([r['err']for r in z])
            # Check for unit discrepancies between source metadata and exported values.
            if e0<.04:scale=1000.
            if not .04<=e0*scale<250.:raise ValueError('uncertainty scale')
        y=np.array([r['y']for r in z])*scale;e=np.array([r['err']for r in z])*scale
        center=np.median(y)if z else np.nan;mad=medscatter(y)if len(y)>=4 else 0.;limit=max(35.,10*mad)
        floors={'HIRES':1.50,'HARPS':1.30,'ESPRESSO':1.}
        jitter=floors[inst]*({'loose':1.8,'tight':.50}.get(mode,1.))
        counts=Counter(str(r['flag'])for r in z);dominant=counts.most_common(1)[0][0]if counts else'-'
        keep=(abs(y-center)<=limit)&(e>0.)&(e<=15.)
        if mode=='strict':keep&=np.array([str(r['flag'])==dominant for r in z],bool)
        active=defaultdict(list)
        for i,r in enumerate(z):
            if keep[i]:active[int(np.floor(r['t']))].append(i)
        for night,ii in sorted(active.items()):
            w=1/e[ii]**2;w/=w.sum()
            times=np.array([z[i]['t']for i in ii]);a=np.array([z[i]['values']for i in ii]);ind=[]
            for c in a.T:
                q=np.isfinite(c)
                ind.append(float(np.average(c[q],weights=w[q]))if q.any()else np.nan)
            nightly.append((w@times,w@(y[ii]-center),np.hypot((np.sum(1/e[ii]**2))**-.5,jitter),inst,group,ind,len(ii)))
        info.append(dict(id=key,mode=mode,era=group,raw=raw_n,unique_finite=len(z),retained=int(sum(keep)),nights=len(active),scale=scale,sigma=float(np.median(e))if z else np.nan,center=center,mad=mad,limit=limit,flags=json.dumps(dict(counts),sort_keys=True)))
    nightly.sort(key=lambda r:r[0])
    if len(nightly)<30:raise ValueError('insufficient usable nights')
    h=factors(key);s=NS(id=key,label=SELECTION[key],star=h,mode=mode,info=info)
    for k,v in zip(('t','y','err','inst','era','act','n'),zip(*nightly)):setattr(s,k,np.array(v))
    return s
def cut(s,q):
    return NS(**{k:v[q]if isinstance(v,np.ndarray)else v for k,v in vars(s).items()})
def proxy(s,name):
    z=s.act[:,VAR.index(name)];stat=np.zeros(len(z));have=np.zeros(len(z),bool)
    for g in np.unique(s.era):
        ok=(s.era==g)&np.isfinite(z)
        if sum(ok)<max(10,.6*sum(s.era==g)):continue
        d=medscatter(z[ok]);d=d if d>1.e-12 else np.std(z[ok])
        if not d>1.e-12:continue
        stat[ok]=np.clip((z[ok]-np.median(z[ok]))/d,-5.,5.);have|=ok
    return stat,have
def nuisance(s,mode='main',omit=False):
    key=s.id;t=s.t
    C=[(s.era==e)*1. for e in sorted(set(s.era))]
    z=(t-np.mean(t))/YEAR;C.append(z)
    if mode=='quadratic':C.append(z**2)
    if mode=='seasonal':
        labels=np.floor((t-t.min())/240.)
        for i in np.unique(labels):
            if sum(labels==i)>=6:C.append((labels==i)*1.)
    if not omit:
        C.append(signal(t,INNER[key]))
        if key==ID1:C.append(signal(t,INNER[key]/2))
    if mode!='basic':
        clocks=[ROT2[key]]if mode=='rotation'else[ROT[key]]
        if mode in ('bothrot','rich'):clocks.extend([ROT2[key],ROT[key]/2])
        if mode=='annual':clocks.extend([YEAR,YEAR/2,29.53059])
        C.extend(signal(t,p)for p in clocks)
        if mode!='noactiv':
            for k in (VAR if mode=='rich'else['S','Ha','dLW']):
                a,ok=proxy(s,k)
                if ok.sum()>=12:C.append(a)
    return np.column_stack(C)
def fitset(s,mode='main',omit=False,y=None):
    X=nuisance(s,mode,omit)
    if mode!='colored':return build(s,X,y)
    dt=abs(s.t[:,None]-s.t[None,:]);V=np.diag(s.err**2)+2.*np.exp(-dt/36.)+2.*np.cos(2*np.pi*dt/ROT[s.id])*np.exp(-dt/60.)
    L=cholesky(V,lower=True,check_finite=False)
    target=s.y if y is None else y
    m=NS(**vars(s));m.y=solve_triangular(L,target,lower=True);m.err=np.ones(len(m.t))
    a=build(m,solve_triangular(L,X,lower=True));a.L=L;a.s=s;a.y=target;return a
def scan_grid(s):
    a=s.star;f0=1/a['hi'];f1=1/a['lo'];return 1/np.linspace(f0,f1,1+max(320,int(np.ceil(15*np.ptp(s.t)*(f1-f0)))))
def profile(a,period):
    f=1./period;dw=1./(13.*np.ptp(a.t));h=a.s.star
    opt=minimize_scalar(lambda q:-grid(a,[1./q]).gain[0],bounds=(max(1/h['hi'],f-dw),min(1/h['lo'],f+dw)),method='bounded',options={'xatol':1.e-12})
    return point(a,1./opt.x)
def coherent(a,p,phi):
    template=np.cos(2*np.pi*(a.t-REF)/p-phi);amp,se,z=signed(a,template);na,se2,nz=signed(a,-template)
    if abs(amp+na)>1.e-7 or abs(z+nz)>1.e-7:raise ValueError('sign flip')
    return dict(amplitude=amp,se=se,z=z,negative=nz)
def control(s):
    a=fitset(s,omit=True);target=-np.sin(2*np.pi*(a.t-B0[s.id])/INNER[s.id]);amp,e,z=signed(a,target);amp0,e0,z0=signed(a,-target)
    if abs(z0+z)>1.e-8:raise ValueError('sign control')
    q=point(a,INNER[s.id])
    return dict(id=s.id,period=INNER[s.id],amplitude=amp,se=e,z=z,negative=z0,free_amp=q['A'],known=CONTROL[s.id],ratio=amp/CONTROL[s.id])
