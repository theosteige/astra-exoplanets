"""Four direct full-frame events, treated as a separate reduction.
Retain the original local period prior and physical host model. This uses
overlapping exposures with the original main fit. Never pool the posteriors.
"""
from hip_host_evidence import *
import hip_ffi_sky as sky
from types import SimpleNamespace
from scipy.special import softmax
from scipy.optimize import brentq
FF=sky.D/'fit';FF.mkdir(exist_ok=True)
def make(mode='column',key='pld25',kind='both',span=.60,ns=5):
    h=Host('single','main',ns=ns)
    segs=[]
    for s in sky.secs:
        d=pd.read_parquet(sky.D/f'ffi_{s}_{mode}.parquet')
        z=sky.measure(d[sky.cut(d,kind)],s,key,span=span)
        info,v=z
        ti=h.E+h.P*sky.CY[s]
        segs.append(SimpleNamespace(sec=s,t=v.t.to_numpy(),cy=sky.CY[s],y=v.flux.to_numpy(),s2=v.err.to_numpy()**2,n=len(v),
            ap='ffi',exptime=d.exp.iloc[0]/86400.,x=v.t.to_numpy()-ti))
    def vec(k):return np.concatenate([getattr(s,k) for s in segs])
    x=vec('x')
    o=SimpleNamespace(sec=sky.secs,E0=h.E,P0=h.P,s=segs,s2=vec('s2'),y=vec('y'),
            x=x,X=np.c_[np.ones(len(x)),x],cy=np.repeat([s.cy for s in segs],[s.n for s in segs]))
    h.w=Visits('ffi',ns,record=o)
    assert o.sec==sky.secs and h.names[12:]==['lns'+str(s) for s in sky.secs]
    h.sample=f'{mode}-{key}-{kind}-{round(100*span)}'
    h.offset=-round((np.log(np.sqrt(o.s2))+.5).sum(),-1)
    return h
def run(case,seed,nlive=372,ns=5,walks=38):
    mode,key,kind,span=case.split('-')
    h=make(mode,key,kind,float(span)/100.,ns=ns)
    f=FF/f'{h.sample}_{seed}_{nlive}'
    if f.with_suffix('.json').exists():return
    print('start',case,seed,nlive,h.offset,h.w.n,ns,walks,flush=True)
    tic=time.monotonic()
    sam=dynesty.NestedSampler(h.loglike,h.pt,h.ndim,nlive=nlive,sample='rwalk',walks=walks,
        bound='multi',bootstrap=0,rstate=np.random.default_rng(seed))
    def progress(r,it,n,*args,**kw):
        if it%nlive==0:print(h.sample,it,n,round(time.monotonic()-tic,1),round(r.logz,3),round(r.delta_logz,4),flush=True)
    sam.run_nested(dlogz=.064,print_func=progress)
    record(sam,f,h,seed,nlive,'rwalk',time.monotonic()-tic)
def contacts(q):
    # Exact T14 and T23 for the transiting branch. Bracket on either side of
    # batman nominal inferior conjunction. T0 is that nominal epoch.
    e=q.e.to_numpy();om=q.w.to_numpy()
    a=q.a.to_numpy();b=q.b.to_numpy();p=q.P.to_numpy();k=q.k.to_numpy()
    ci=b*(1.+e*np.sin(om))/(a*(1.-e*e))
    f0=np.pi/2.-om
    def z2(df):
        f=f0+df
        r=a*(1.-e*e)/(1.+e*np.cos(f))
        return r*r*(np.sin(df)**2+(np.cos(df)*ci)**2)
    def M(df):
        f=f0+df
        E=np.arctan2(np.sqrt(1.-e*e)*np.sin(f),e+np.cos(f))
        return E-e*np.sin(E)
    def root(sign,contact):
        lo=np.zeros_like(e);hi=np.ones_like(e)*np.pi/2.
        for _ in range(40):
            x=(lo+hi)/2.
            inside=z2(sign*x)<contact**2
            lo=np.where(inside,x,lo)
            hi=np.where(~inside,x,hi)
        return ((M(sign*x)-M(0.)+np.pi)%(2.*np.pi)-np.pi)*p*(12./np.pi)
    t1,t2,t3,t4=[root(sg,1.+edge*k) for sg,edge in [(-1,1),(-1,-1),(1,-1),(1,1)]]
    return q.assign(dur=t4-t1,ingress=60.*(t2-t1),next_T=q.epoch+3.*p,amp=np.exp(q.lnA),rho=np.exp(q.lnrho))
def summary(case,show=False):
    files=sorted(FF.glob(case+'_*.json'))
    q=pd.concat([pd.read_parquet(f.with_suffix('.parquet'))for f in files],ignore_index=True)
    w=softmax(q.logwt.to_numpy()+np.log(q.dens.to_numpy()/(.6*q.dens.to_numpy()+.4)))
    q=contacts(q)
    rows=[]
    for name in q.columns:
        x=q[name].to_numpy()
        j=np.argsort(x)
        v=np.interp([.025,.16,.5,.84,.975],np.cumsum(w[j])-.5*w[j],x[j])
        rows.append(dict(case=case,param=name,median=v[2],lo=v[2]-v[1],hi=v[3]-v[2],p025=v[0],p975=v[-1],ess=1./(w@w)))
    tab=pd.DataFrame(rows)
    if show:print(tab[tab.param.isin(['epoch','P','Rp','b','e','dur','next_T','ingress','amp','rho'])].iloc[:,1:].round(6).to_string(index=False))
    return q,w,tab
def gather():
    cases=sorted(set(f.stem.split('_')[0]for f in FF.glob('*.json')))
    tab=pd.concat([summary(c)[-1]for c in cases],ignore_index=True)
    tab.to_csv(sky.D/'fit_quantiles.csv',index=False)
    print(tab.pivot(index='case',columns='param',values='median')[['epoch','P','Rp','b','e','dur','ingress','amp','rho']].round(6))
if __name__=='__main__':
    for x in sys.argv[1:]:
        if x=='table':gather()
        elif x=='check':
            h=make()
            x=h.pt(np.full(h.ndim,.5));x[2]=2.8;x[3]=.31
            print(h.sample,h.offset,h.loglike(x),h.names,h.w.n)
            z=h.decode(x)
            x[4]=0.
            t=pd.DataFrame([x],columns=h.names)
            for k,v in zip('m R u v k b a pr f dens'.split(),h.decode(x)):t[k]=v
            assert abs(contacts(t).dur.iloc[0]/24.-duration(t.P.iloc[0],t.k.iloc[0],t.b.iloc[0],t.a.iloc[0]))<1.e-8
        else:
            c,*args=x.split(':')
            run(c,*map(int,args))
