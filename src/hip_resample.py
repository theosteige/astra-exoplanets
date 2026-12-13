"""Full-search resampling and injection experiments. See reports/hip8152_tests.md."""
from hip_phot import *
from vet import Window
from bls import search
import sys
BS=OUT/'bootstrap'
P0=40.7533942243
E0=4275.9143523
K0=.02697844
B0=.3473
D0=.248474
U0=.28243
V0=.24020
@lru_cache(None)
def products(no_planet=True):
    b={}
    for s in SEC:
        h=native(s)
        f=h['PDCSAP_FLUX'].copy()
        t=h['TIME']
        if no_planet:f/=model(t,P0,E0,K0)
        b[s]=dict(TIME=t,QUALITY=h['QUALITY'],PDCSAP_FLUX=f)
    return b
def model(t,p,e,k):
    d=D0*(p/P0)**(1/3)
    v=delta(t,p,e)
    flux=np.ones(len(t))
    m=abs(v)<d*.55
    flux[m]+=transit(v[m],p,k,B0,d,U0,V0)*1e-6
    return flux
def pprep(inputs):
    z,_,a=prepare(HIP,.958,.838,products=inputs)
    return z['t'],z['y'],z['w'],z['sec'],a
@lru_cache(None)
def blank():return pprep(products())
def measure(t,y,w,s,tau1,inj=False,pp=P0,ep=E0,k=K0):
    q=search(t,y,w,tau1,plo=.47,phi=42.,step=.30,res=5.,keep=65)
    sel=q[q.sign==1].reset_index(drop=True);inv=q[q.sign==-1].reset_index(drop=True)
    win=Window(t,y,w,s)
    rec={}
    for c,z in (('d',sel),('u',inv)):
        r=z.iloc[0]
        rec.update({c+'_'+j:r[j] for j in 'snr period t0 dur depth'.split()})
        v=win.assess(r.period,r.t0,r.dur,1 if c=='d' else -1)
        rec.update({c+'_'+k:v.get(k,np.nan) for k in 'nsec_evt nevt z nosec n3 nsec2 chi bp smin'.split()})
    if not inj:return rec
    du=D0*(pp/P0)**(1/3)
    v=delta(t,pp,ep);ori=np.abs(v)<.5*du
    wt=w[ori]
    cnt=np.rint((t[ori]-ep)/pp).astype(int)
    _,nc=np.unique(cnt,return_counts=True)
    rec.update(pi=pp,ei=ep,di=du,ki=k,nev=len(nc),ncad=ori.sum(),nev5=(nc>=5).sum(),nev12=(nc>=12).sum(),nsec_inj=len(np.unique(s[ori])),raw_ppm=k**2*1.e6,
      box_ppm=(-np.average(y[ori],weights=wt)*1e6 if len(wt) else None),box_z=(-np.sum(y[ori]*wt)/np.sqrt(wt.sum()) if len(wt) else None))
    mid=(np.min(t)+np.max(t))*.5
    tc=mid-delta(mid,pp,ep)
    match=(np.abs(sel.period/pp-1)*np.ptp(t)<.5*du)&(np.abs(delta(tc,sel.period,sel.t0))<du*.5)
    rec.update(match1=bool(match.iloc[0]),match65=bool(match.any()),ordmatch=int(np.argmax(match.to_numpy())+1) if match.any() else None)
    r=sel.iloc[0]
    sub=abs(delta(t,r.period,r.t0))<r.dur*.5
    rec.update(recall=np.sum(sub&ori)/max(1,ori.sum()),precision=np.sum(sub&ori)/max(1,sub.sum()))
    rec.update(intersection_over_union=np.sum(sub&ori)/max(1,np.sum(sub|ori)))
    return rec
def draw(g,kind):
    t,y,w,s,a=blank()
    if kind=='actual':
        with np.load(ROOT/f'{HIP}.npz') as h:
            tr,yr,wr,sr,ar=pprep(products(False))
            for key,d in zip(['t','y','w','sec','tau1'],[tr,yr,wr,sr,ar]):
                assert np.allclose(h[key],d,rtol=1e-10,atol=1e-14)
        return dict(measure(tr,yr,wr,sr,ar,True))
    if kind=='removed':return measure(t,y,w,s,a)
    if kind in ['inject','readd','weak']:
        pp,ep,k=P0,E0,K0
        if kind!='readd':
            pp=g.uniform(25.,42.);ep=E0+g.random()*pp
            if kind=='weak':k=g.uniform(.013,.033)
        ans={}
        for sec,h in products().items():
            ans[sec]=dict(h,PDCSAP_FLUX=h['PDCSAP_FLUX']*model(h['TIME'],pp,ep,k))
        return measure(*pprep(ans),True,pp,ep,k)
    x=y.copy();q=w.copy()
    for sec in SEC:
        m=s==sec
        if kind=='wild':
            block=g.uniform(.75,1.5)
            i=np.floor((t[m]-t[m].min())/block+g.random()).astype('i4')
            x[m]*=g.choice([-1,1],size=i.max()+1)[i]
        elif kind=='rotate':
            j=g.integers(m.sum())
            x[m]=np.roll(y[m],j);q[m]=np.roll(w[m],j)
        elif kind=='both':
            j=g.integers(m.sum())
            x[m]=np.roll(y[m],j)*g.choice([-1.,1.]);q[m]=np.roll(w[m],j)
        else:raise KeyError(kind)
        x[m]-=np.average(x[m],weights=q[m])
    return measure(t,x,q,s,a)
def run(args):
    BS.mkdir(exist_ok=True,parents=True)
    for arg in args:
        lbl,seed,n=arg.split(':')
        start=time.monotonic()
        for i in range(int(n)):
            rng_seed=int(seed)+i
            dest=BS/f'{lbl}_{rng_seed}.json'
            if dest.exists():continue
            g=np.random.default_rng(rng_seed)
            q=draw(g,lbl)
            q.update(method=lbl,seed=rng_seed)
            tmp=dest.with_suffix('.tmp')
            tmp.write_text(json.dumps(q,default=lambda x:x.item(),separators=(',',':')))
            tmp.replace(dest)
            if i<2 or (i+1)%10==0:
                print(lbl,rng_seed,'n',i+1,'time',round(time.monotonic()-start,1),*[round(q[j],5) for j in ('d_snr','d_period','u_snr','u_period')],q.get('match1'),flush=True)
if __name__=='__main__':run(sys.argv[1:])

