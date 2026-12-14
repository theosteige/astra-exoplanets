"""Prospective cadence-only information for circular signals and external phase predictions."""
from uv_join import *
from functools import lru_cache
NOMINAL={'H03':1.65,'H15':1.65,'Ck':3.10,'Cj':2.35,'UVES':3.5}
PLANETS={'u00':[7.3705,36.059,5094.105],'u01':[17.133,24.329,106.3],'u02':[3.9306,9.1247,55.661],
         'u03':[],'u05':[],'u06':[15.819],'u07':[20.129,26.161]}
def aggregate(rows,k,role):
    b=defaultdict(list)
    for z in rows:
        if z['id']!=k or not int(z[role]):continue
        b[(z.get('era','UVES'),int(z['night']))].append(num(z['bjd']))
    counts=Counter(t[0]for t in b)
    names=[n for n in b if counts[n[0]]>=4]
    t=np.array([np.mean(b[j])for j in names]);inst=np.array([j[0]for j in names],str)
    err=np.asarray([NOMINAL[i]for i in inst])
    return t,inst,err
def basis(t,p,ref):
    x=(t-ref)*2.*np.pi/p;return np.column_stack([np.cos(x),np.sin(x)])
def white(t,inst,err,id,ref):
    if not len(t):return np.zeros((0,0))
    offset=np.column_stack([(inst==g)*1. for g in np.unique(inst)])
    # Allow instrument offsets, a linear trend and all nuisance clocks including disputed signals.
    X=np.column_stack([offset,(t-ref)/365.25]+[basis(t,p,ref)for p in PLANETS[id]])
    U,w,_=np.linalg.svd(X/err[:,None],full_matrices=False);Q=U[:,w>np.max(w)*1.e-9]
    return (np.eye(len(t))-Q@Q.T)/err[None,:]
def solve(s,d,v):
    id=s['id'];t,a,e=d;u,b,f=v
    ref=np.mean(t);x=white(t,a,e,id,ref);y=white(u,b,f,id,ref)
    p0,p1,m=(num(s[k])for k in ('pin','pout','mass'))
    pp=np.geomspace(p0,p1,81)
    rot=np.arange(16)*2.*np.pi/16.
    g=np.c_[np.cos(rot),np.sin(rot)]
    rows=[]
    for p in pp:
        sig=x@basis(t,p,ref);uv=y@basis(u,p,ref);unit=K(1.,p,m)
        mag=np.linalg.norm(sig@g.T,axis=0);z=np.linalg.norm(uv@g.T,axis=0)
        j=np.where(np.abs(t-ref)>1.e-4,t-ref,0.)[:,None];a0=basis(t,p,ref)
        for i,(sa,ca)in enumerate(g):
            derivative=x@((j*(a0@np.array([ca,-sa]))[:,None])[:,0])
            design=np.c_[sig,derivative];A=design.T@design
            if np.linalg.cond(A)>1.e14:ph=np.inf
            else:
                q=np.array([[-ca,sa,h]for h in (u-ref)]) if len(u) else np.zeros((1,3))
                if len(u):
                    # A cos(wt) + B sin(wt) = K cos(wt - atan2(B,A)). Derivative wrt w.
                    # Perturbation of effective phase is (t-ref)dw - dphi.
                    q[:,0:2]*=-1
                    ph=np.sqrt(np.mean(np.sum((q@np.linalg.inv(A))*q,axis=1)))/(10.*unit*2*np.pi)
                else:ph=np.inf
            rows.append((p,i,mag[i]*unit,z[i]*unit,ph))
    res=np.array(rows);d3=res[:,2]*3.;d10=res[:,2]*10;v3=res[:,3]*3.;v10=res[:,3]*10.;ph=res[:,4]
    return dict(id=id,host=s['target_name'],nobs=len(t),nights=len(set(map(int,t))),years=np.ptp(t)/365.25,uv_nights=len(u),uv_years=np.ptp(u)/365.25 if len(u) else 0.,
        d3=np.median(d3),d10=np.median(d10),d10hi=np.percentile(d10,90),v3=np.median(v3),v10=np.median(v10),v10hi=np.percentile(v10,90),
        phase10=np.median(ph),frac10=np.mean((ph<.12)&(d10>=5.)&(v10>=3.5)),frac3=np.mean((ph*10./3.<.12)&(d3>=5.)&(v3>=3.5)))
def compute():
    if (UV/'allocation.json').exists():raise FileExistsError
    out=[];z=read(UV/'legacy_mask.csv.gz');w=read(UV/'uv_mask.csv.gz')
    for s in chosen():
        k=s['id'];r=solve(s,aggregate(z,k,'use'),aggregate(w,k,'reserve'));out.append(r)
        print(k,r['nights'],r['uv_nights'],*[round(float(r[q]),3)for q in ('d3','d10','v3','v10','v10hi','phase10','frac10')])
    write(UV/'power.csv',out)
if __name__=='__main__':compute()
