from wide_search import *
from tic425_phot import body,HOME,T,delta,template,SECS
import time,hashlib
MC=HOME/'resample';MC.mkdir(exist_ok=True)
def same(bag,tau):
    hits=[]
    if len(bag)>=2:
        offset=min(u[-1][0] for u in bag)
        stop=max(u[-1][-1] for u in bag)
        X=np.zeros((stop-offset+1,4))
        for h in WIDTHS:
            pmin=max(12.,(h/24./(tau*1.78))**3)
            pmax=min(730.,(h/24./(tau*.28))**3)
            if pmin>pmax:continue
            minus=[];plus=[];allids=[]
            size=2*int(np.ceil(.87*h/24.*BINS))+1
            for sec,tt,wn,cs,ind in bag:
                r=win(tt,wn,cs,ind,h)
                if not r:continue
                ids,z,w,c=r;ids=ids-offset;allids.append(ids)
                X[ids,0]=z;X[ids,1]=w;X[ids,2]=c;X[ids,3]=sec
                for sign,arr in [(1,plus),(-1,minus)]:
                    zz=sign*z
                    if zz.max()<=3.:continue
                    q=np.flatnonzero((zz>3.)&(zz>=maximum_filter1d(zz,size)))
                    if len(q):arr.extend(ids[q[np.argsort(-zz[q])[:14]]])
            for sign,arr in [(1,plus),(-1,minus)]:
                if len(arr)<2:continue
                ids=np.asarray(arr,dtype='i4')
                ix=np.sort(ids[np.argsort(-sign*X[ids,0])[:52]])
                for nmin in [2,3]:
                    a=peaks(X,ix,offset,sign,tau,h,pmin,pmax,nmin)
                    if a is not None:hits.append(a)
            for ids in allids:X[ids]=0.
    out=np.empty((0,len(NAMES)+4))
    if hits:
        out=np.vstack(hits);out[:,0:2]+=offset
    return out

@lru_cache(None)
def base():
    with np.load(ROOT/f'{T}.npz') as a:
        t,y,w,ss=[a[v]for v in ['t','y','w','sec']]
        tau=float(a['tau1'])
    m=body(0)
    # Remove an approximation of the discovered transit but retain residuals.
    fixed=m.depth*template(m,delta(t,m.period,m.epoch),1./120.)*1.e-6
    d=[]
    for s in sorted(SECS):
        v=ss==s
        tt=t[v];wt=w[v];yy=y[v]
        rel=tt-tt.mean()
        ids=np.arange(round(tt.min()*BINS),round(tt.max()*BINS)+1,dtype=int)
        imm=np.c_[wt,rel*wt,rel**2*wt]
        d.append((s,tt,wt,yy,imm,ids,fixed[v]))
    return d,tau
def replica(mode,seed):
    rng=np.random.default_rng(seed)
    seq,tau=base();bag=[]
    m=body(0)
    offset=rng.uniform(.25,m.period-.25)
    for sec,t,w,y,H,ids,planet in seq:
        z=y.copy()
        if mode!='orig':
            if mode!='rollall':z=z+planet
            if mode.startswith('roll') or mode.startswith('add'):
                z=np.roll(z,rng.integers(1,len(t)))
            elif mode.startswith('wild'):
                size=float(mode[4:])/24.
                g=np.floor((t-t.min())/size+rng.uniform()).astype(int)
                z=z*rng.choice([-1.,1.],size=g.max()+1)[g]
            elif mode!='subtract':raise ValueError(mode)
            if mode.startswith('add'):
                z-=m.depth*float(mode[3:])*1.e-6*template(m,delta(t,m.period,m.epoch+offset),1./120.)
        cs=np.zeros((len(t)+1,5))
        cs[1:]=np.cumsum(np.c_[H,z*w,z*H[:,1]],axis=0)
        bag.append((sec,t,np.median(w),cs,ids))
    a=same(bag,tau)
    if mode=='orig':
        with np.load(WD/f'{T}.npz')as v:
            np.testing.assert_allclose(a,v['H'],rtol=2.e-7,atol=2.e-6)
    records=[]
    for sign in (1,-1):
        h=a[(a[:,17]==sign)&(a[:,7]>0.)]
        if not len(h):continue
        h=h[np.argsort(-h[:,7])]
        P=h[:,3]/BINS;Te=h[:,0]/BINS
        jm=(abs(P/m.period-1.)<.00008)&(abs(delta(Te,m.period,m.epoch+(offset if mode.startswith('add')else 0.)))<.09)
        hz=h[:,7]
        def top(mask):return float(hz[mask].max(initial=0))
        v=(h[:,10]>=3)&(h[:,9]>=4)&(h[:,8]>=5)&(h[:,6]<9.)&(h[:,13]>-2.5)
        trial=(h[:,10]>=4)&(h[:,9]>=6)
        r=(hz>=9.51775)
        d=trial&(h[:,13]>=2.0217)&(h[:,5]>=8.8940)
        b=h[v][0] if v.any()else np.full(h.shape[1],np.nan)
        records.append(dict(mode=mode,seed=seed,sign=sign,top=hz[0],any3=top(h[:,9]>=3),recurring=top(v),at4=top(h[:,10]>=4),
            at6=top(h[:,9]>=6),at46=top(trial),strict=top(d),same=top(jm),same_tall=top(jm&trial),atleast=int((r&trial).any()),
            visits=h[:,9].max(),sectors=h[:,10].max(),p=b[3]/BINS,epoch=b[0]/BINS,z=b[4],rank=b[7],drop=b[5],weak=b[13],power=b[9],
            span=b[10],depth=b[14]*1e6,duration=b[18]))
    return records
def test():
    for j,mode in enumerate(['orig','subtract','rollall','roll','wild1','wild6','add1']):
        st=time.monotonic();v=replica(mode,77621+j)
        print(mode,round(time.monotonic()-st,3),pd.DataFrame(v)[['top','recurring','at46','same','p','z','weak']].round(3).values.tolist(),flush=True)
def run(a,b,modes):
    st=time.monotonic()
    for i in range(a,b):
        for j,mode in enumerate(modes):
            path=MC/f'{mode}_{i:05}.csv'
            if path.exists():continue
            seed=10000000+i*16
            r=[x for n in range(seed,seed+16)for x in replica(mode,n)]
            pd.DataFrame(r).to_csv(path.with_suffix('.partial'),index=False)
            path.with_suffix('.partial').replace(path)
        print(i,len(modes),round(time.monotonic()-st,2),flush=True)
def summary():
    a=pd.concat([pd.read_csv(p)for p in sorted(MC.glob('*.csv'))],ignore_index=True)
    x=a.groupby(['mode','sign']).agg(trials=('top','size'),max_any=('top','max'),max6=('at46','max'),
       atany=('top',lambda x:sum(x>=9.51775)),at3=('recurring',lambda x:sum(x>=9.51775)),at4=('at4',lambda x:sum(x>=9.51775)),
       at6=('at6',lambda x:sum(x>=9.51775)),both=('atleast','sum'),allrule=('strict',lambda x:sum(x>=9.51775)),
       recovered=('same',lambda x:sum(x>6.15)),high=('same',lambda x:sum(x>=9.51775)))
    x.to_csv(HOME/'replay.csv')
    print(x.round(3).to_string(),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    elif sys.argv[1]=='summary':summary()
    else:run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3:])
