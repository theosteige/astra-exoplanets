"""Paired-seed orbital search with full intervening-event, parity and secondary tests."""
from uf_events import *

def proposals(B,lo,hi,s):
    seeds_by_epoch=[seeds(b,s)for b in B]
    time=[];period=[];cycle=[];pairs=[];upper=0
    for i,x in enumerate(B):
        for j,y in enumerate(B[i+1:],i+1):
            if x['end']>y['start']:raise ValueError('chronology')
            kmax=int(np.floor((y['end']-x['start'])/lo))
            upper+=len(x['t'])*len(y['t'])*kmax
            if not len(seeds_by_epoch[i])or not len(seeds_by_epoch[j]):continue
            corners=np.array(np.meshgrid(seeds_by_epoch[i],seeds_by_epoch[j],np.arange(1,kmax+1),indexing='ij')).reshape(3,-1)
            p=(corners[1]-corners[0])/corners[2]
            good=(p>=lo)&(p<=hi)
            if not np.any(good):continue
            time.extend(corners[0,good]);period.extend(p[good]);cycle.extend(corners[2,good].astype(int))
            pairs.extend([x['sec']*1000+y['sec']]*int(good.sum()))
    return np.asarray(period),np.asarray(time),np.asarray(cycle),np.asarray(pairs),upper

def depth(d,k=0,m=None):
    w=1./d[:,:,k+1]**2
    if m is not None:w=w*m
    A=(d[:,:,k]*w).sum(axis=1);V=w.sum(axis=1)
    return A/np.maximum(V,1e-12),1./np.sqrt(np.maximum(V,1e-12)),A/np.sqrt(np.maximum(V,1e-12))

def calc(B,p,c,r,s):
    d,n,sector=periodic(B,p,c)
    dep,err,z=depth(d)
    dp,ep,zp=depth(d,2)
    a,ea,_=depth(d,0,n%2==0);b,eb,_=depth(d,0,n%2==1)
    w=1./d[:,:,1]**2
    q=w*d[:,:,0]*s
    other_w=w.sum(axis=1)[:,None]-w
    loo=np.divide(q.sum(axis=1)[:,None]-q,np.sqrt(np.maximum(other_w,1e-10)),where=other_w>1e-8,out=np.zeros_like(q))
    peak=s*d[:,:,0]/d[:,:,1]
    secz=np.column_stack([depth(d,0,sector==j['sec'])[2]*s for j in B])
    secondary=depth(periodic(B,p,c+.5*p)[0])[2]*s
    return dict(period=p,t0=c,z=s*z,depth_ppm=dep*1.e6,depth_err=err*1.e6,z_psf=s*zp,psf_ppm=dp*1.e6,psf_err=ep*1.e6,
        radius=r*RATIO*np.sqrt(np.maximum(0.,s*dep)),n=(w>0).sum(axis=1),positive=(peak>1.).sum(axis=1),
        sector_support=(secz>1.).sum(axis=1),maxevent=np.max(peak,axis=1),drop=np.min(loo,axis=1),secondary=secondary,
        odd_even=(a-b)/np.hypot(ea,eb),channel_z=(dep-dp)/np.hypot(err,ep),
        wmax=np.max(w,axis=1)/np.maximum(1.e-10,np.sum(w,axis=1)))

def cuts(t):
    return dict(events=t['positive']>=3,two_sectors=t['sector_support']>=2,stat=t['z']>=7.5,loo=t['drop']>=4.,psf=t['z_psf']>=2.5,
               weight=t['wmax']<=.6,parity=abs(t['odd_even'])<3.5,channels=abs(t['channel_z'])<4.,second=t['secondary']<3.5,
               size=(t['radius']>0.)&(t['radius']<=2.5))

def native(t,i):return {k:v[i].item()for k,v in t.items()}

def fields(t,i):
    checks=cuts(t)
    return dict(**native(t,i),failed=','.join(k for k,u in checks.items()if not u[i]))

def scan(B,lo,hi,r,s):
    P,C,K,PAIR,upper=proposals(B,lo,hi,s);n=len(P)
    if not n:return [],0,upper
    best=[]
    for first in range(0,n,2500):
        use=slice(first,first+2500);scores=calc(B,P[use],C[use],r,s)
        passed=np.logical_and.reduce(list(cuts(scores).values()))
        ids=np.union1d(np.argsort(-scores['z'],kind='stable')[:12],np.flatnonzero(passed))
        for j in ids:
            a=fields(scores,j)
            best.append(dict(sign=s,hours=float(B[0]['h']*24),cycle=int(K[j+first]),pair=int(PAIR[j+first]),**a))
    best.sort(key=lambda t:-t['z'])
    return [x for j,x in enumerate(best)if j<12 or not x['failed']],n,upper

def controls(B,p,c,r,s=1):
    t=calc(B,np.array([p]),np.array([c]),r,s)
    return fields(t,0)
def study(vs,lo,hi,r,widths=WIDTH):
    outputs=[];volume=[]
    for h in widths:
        B=[bank(v,h)for v in vs]
        for s in (1,-1):
            a,n,u=scan(B,lo,hi,r,s)
            outputs.extend(a)
            volume.append(dict(hours=float(h*24),sign=s,examined=n,bound=u,valid_centers=sum(b['ok']for b in B)))
    outputs.sort(key=lambda q:-q['z'])
    return outputs,volume

def family(fits,trial):
    for t in fits:
        t['gauss_bound']=float(min(1.,trial*ndtr(-t['z'])))
        if t['gauss_bound']>=.01:t['failed']=(t['failed']+',multiple').strip(',')
    best=max([t['z']for t in fits if t['sign']==-1 and not t['failed']],default=0.)
    for t in fits:t['qualified']=t['sign']==1 and not t['failed'] and t['z']>best
    return best
