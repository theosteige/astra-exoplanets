"""Sparse-period transit search in the two calibrated SPOC channels. Durations in days."""
from ih_fetch import *
import ll_scan as ls
import uf_events as ev
from uf_search import calc,depth,native
from scipy.special import ndtr
RATIO=109.076
def setup(x,A):
    v=ls.bin4(x,A);t=v['t']
    if len(t)<450 or np.any(np.diff(t)<=0.)or abs(np.median(np.diff(t))/ls.TICK-1)>.04:raise ValueError('measurement binning')
    v['floor']={k:max(1e-11,ls.mad(np.diff(v[k])[np.diff(t)<1.6*ls.TICK])/np.sqrt(2.))for k in ls.TRACE}
    v['yc']=v['y']
    return prepare(v)
def prepare(v):
    return dict(v,y=np.column_stack([v[k]for k in ('pdc','sap')]),noise=np.array([v['floor'][k]for k in ('pdc','sap')]),sec=v['sector'],dt=ls.TICK)
def hours(r,m,p):return 1.8149*r*(p/m)**(1./3.)
def widths(r,m,lo,hi):
    g=np.array([.62,.81,1.06,1.38,1.8,2.34,3.05,3.97,5.17,6.73,8.77])
    return g[(g>=.36*hours(r,m,lo))&(g<=1.35*hours(r,m,hi))]/24.
def topseeds(b,s,limit):
    a=b['profile'][:-1];z=s*a[:,0]/a[:,1]
    mask=(z>=1.55)&(s*a[:,2]/a[:,3]>=-1.5)
    j=np.flatnonzero(mask);idx=[]
    for i in j[np.argsort(-z[j],kind='stable')]:
        if any(abs(i-u)<9 for u in idx):continue
        idx.append(i)
        if len(idx)==limit:break
    return b['t'][idx]
def proposals(B,lo,hi,s):
    seed=[topseeds(b,s,7 if len(B)>15 else 12)for b in B]
    P=[];C=[];pair=[];bound=0
    for i,a in enumerate(B):
        for j,b in enumerate(B[i:],i):
            if i!=j and a['end']>b['start']:raise ValueError('chronology')
            kmax=int(np.floor((b['end']-a['start'])/lo))
            bound+=len(a['t'])*len(b['t'])*kmax
            if kmax<1 or not len(seed[i])or not len(seed[j]):continue
            x,y,k=np.meshgrid(seed[i],seed[j],np.arange(1,kmax+1),indexing='ij')
            p=(y-x)/k;use=(p>=lo)&(p<=hi)
            if not use.any():continue
            P.append(p[use]);C.append(x[use]);pair.append(np.full(P[-1].shape,a['sec']*1000+b['sec']))
    return [np.concatenate(a)if a else np.array([])for a in [P,C,pair]],bound
def stage(B,p,c,s):
    # Same nearest timing grid as ev.periodic. Evaluate each supported cycle, including gaps.
    nume=np.zeros(len(p));w=np.zeros(len(p))
    for b in B:
        n=np.ceil((b['start']-c)/p)
        for d in range(int(np.ceil((b['end']-b['start'])/min(p)))+1):
            u=c+(n+d)*p-b['start']
            if min(u)>b['end']-b['start']+b['step']:break
            idx=np.rint(u/b['step']).astype(int)
            valid=(idx>=0)&(idx<len(b['t']))
            if not np.any(valid):continue
            t=b['profile'][idx[valid]];weight=1./t[:,1]**2
            nume[valid]+=t[:,0]*weight;w[valid]+=weight
    return s*nume/np.sqrt(np.maximum(1.e-12,w))
def bank_score(B,p,c,s,r):
    ans=calc(B,p,c,r,s)
    for a,b in [('z_psf','sap_z'),('psf_ppm','sap_ppm'),('psf_err','sap_err')]:ans[b]=ans.pop(a)
    return ans
def filters(t):
    pair=(t['n']==2)&(t['positive']==2)&(t['drop']>=5.5)&(t['z']>=8.)
    usual=(t['positive']>=3)&(t['drop']>=4.)&(t['z']>=7.5)
    return dict(support=bool(pair or usual),two_sectors=t['sector_support']>=2,sap=t['sap_z']>=2.5,
                weight=t['wmax']<=.60,parity=abs(t['odd_even'])<3.5,second=t['secondary']<3.5,size=0.<t['radius']<=2.5)
def scan(B,s,r,m,lo,hi):
    (P,C,J),bound=proposals(B,lo,hi,s)
    if not len(P):return [],0,bound
    z=np.concatenate([stage(B,P[i:i+16000],C[i:i+16000],s)for i in range(0,len(P),16000)])
    # Retain 10 strongest plus every template meeting the preliminary statistical gate.
    pick=np.unique(np.r_[np.argsort(-z,kind='stable')[:10],np.flatnonzero(z>=7.5-1.e-7)])
    fits=[]
    for use in np.array_split(pick,int(np.ceil(len(pick)/2000))):
        a=bank_score(B,P[use],C[use],s,r)
        if np.max(abs(a['z']-z[use]))>1.e-5:raise ValueError('prefilter')
        for k,j in enumerate(use):
            t=native(a,k);t['sign']=s;t['hours']=B[0]['h'].item()*24 if hasattr(B[0]['h'],'item')else float(B[0]['h']*24)
            t['pair']=int(J[j]);t['hours_fraction']=t['hours']/hours(r,m,t['period'])
            t['bank_fail']=','.join(u for u,v in filters(t).items()if not v)
            fits.append(t)
    fits.sort(key=lambda t:-t['z'])
    return [t for i,t in enumerate(fits)if i<10 or not t['bank_fail']],len(P),bound
def refit(vs,p,c,h,s,r):
    vs=[dict(v,y=v['yc'])for v in vs]
    a=ls.events(vs,p,c,h);b=ls.events(vs,p,c+.5*p,h)
    d,e,z=ls.joint(a)
    ar,br=[ls.joint([t for t in a if t['cycle']%2==i])for i in (0,1)]
    q=float((ar[0]-br[0])/np.hypot(ar[1],br[1]))
    loo=min([s*ls.joint(a[:j]+a[j+1:])[2]for j in range(len(a))],default=0.)
    sectors=[s*ls.joint([u for u in a if u['sector']==k])[2]for k in sorted({u['sector']for u in a})]
    peak=[s*t['pdc']/t['pdc_err']for t in a];darkest=max(peak,default=0.)
    res=dict(n=len(a),positive=sum(t>1. for t in peak),sector_support=sum(t>1. for t in sectors),
             ppm=d*1.e6,err_ppm=e*1.e6 if a else None,z=s*z,sap_z=s*ls.joint(a,'sap')[2],
             secondary=s*ls.joint(b)[2],odd_even=q,drop=loo,maxevent=darkest,
             max_aux=max(abs(ls.joint(a,k)[2])for k in ls.TRACE[2:]),radius=RATIO*r*math.sqrt(max(0.,s*d)))
    return res,a
def assess(vs,r,t):
    u,a=refit(vs,t['period'],t['t0'],t['hours']/24.,t['sign'],r)
    gate=filters(dict(u,wmax=t['wmax']));gate['aux']=u['max_aux']<4.5
    gate['density']=.32<=t['hours_fraction']<=1.35
    fail=','.join(k for k,x in gate.items()if not x)
    t.update({'local_'+k:v for k,v in u.items()});t['local_fail']=fail
    t['joint_z']=min(t['z'],u['z'])
    return a
def study(vs,pars,forced=None):
    r,m,lo,hi=pars
    results=[];vol=[];events=[]
    for h in (widths(*pars)if forced is None else forced):
        B=[ev.bank(v,h)for v in vs]
        for s in (1,-1):
            fits,n,b=scan(B,s,*pars)
            for f in fits:
                e=assess(vs,r,f)
                f['ticket']=len(results)+1
                events.extend([dict(ticket=f['ticket'],**u)for u in e]);results.append(f)
            vol.append(dict(hours=float(h*24),sign=s,examined=n,bound=int(b),valid_centers=sum(x['ok']for x in B)))
    results.sort(key=lambda f:-f['joint_z'])
    return results,vol,events
