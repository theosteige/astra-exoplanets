"""Recover published pipeline events on their input sectors, assess withheld photometry."""
from vet import *
from functools import lru_cache
def arr_box(win,mid,d):
    a,b=np.searchsorted(win.t,[mid-.5*d,mid+.5*d])
    return win.cw[b]-win.cw[a],win.cs[b]-win.cs[a]
def search_local(win,p,e,d,sign=1,zprior=8.,wide=1.,factor=1.0,steps=11):
    # No information from held out sectors enters this refinement.
    cycles=win.events(p,e,d*2)['k']
    if not len(cycles):return p,e,d,0.,0.,np.nan
    ctr=np.median(cycles);span=max(1.,cycles.max()-cycles.min())
    recenter=e+p*ctr
    size=wide
    span0=np.array([-.65,-.41,-.25,-.14,-.085,-.034,0,.034,.085,.14,.25,.41,.65])*size
    if steps>11:span0=np.linspace(-.65,.65,steps)*size
    c0=(span0[:,None]*d*.6).ravel()
    c1=(span0*d/span).ravel()
    a,b=[v.ravel() for v in np.meshgrid(c0,c1)]
    x=recenter+a[:,None]+(cycles[None,:]-ctr)*(p+b[:,None])
    best=-1e10
    for ratio in [1.,.75,1.22,.58,1.50]:
        dur=np.clip(d*ratio,.009,min(.2*p,.52))
        w,u=arr_box(win,x,dur)
        wt=w.sum(axis=1);s=u.sum(axis=1)*sign
        z=s/np.sqrt(np.maximum(wt,1.))
        cost=(a/(.32*d*size))**2+(b*span/(.49*d*size))**2+np.log(ratio)**2/.42**2
        score=z-.5*factor*cost/max(5.,min(14.,zprior))
        score[wt<.12*wt.max()]=-1e10
        i=np.argmax(score)
        if score[i]>best:
            best=score[i]
            result=(p+b[i],e+a[i]-b[i]*ctr,dur,z[i],s[i]/max(wt[i],1.),ctr)
    if best==-1e10:return p,e,d,0.,0.,np.nan
    return result
def prefixes(stats,prefix='',cols=None):
    return {prefix+k:v for k,v in stats.items() if not cols or k in cols}
@lru_cache(None)
def events_all():
    return pd.read_parquet(D/'events.parquet').set_index('tic').sort_index()
def companion(tic,p,e,d,dep,z):
    a=events_all()
    if tic not in a.index:return {}
    q=a.loc[[tic]].copy()
    rat=q.period/p
    q['fac']=np.minimum.reduce([abs(rat/h-1) for h in [1,.5,2,3,4,1/3,1/4]])
    f=q[q.fac<.004].sort_values('max_mult_ev',ascending=False)
    if len(f)==0:return {}
    xy=f[(f.depth>=1.9*dep)&(f.max_mult_ev>=.85*z)&(f.max_mult_ev>5)]
    o=xy.iloc[0] if len(xy) else f.iloc[0]
    phase=delta(o.time0bt,p,e)/p
    return dict(bigger=len(xy),nsame=len(f),bfper=o.period,bfdep=o.depth,bfz=o.max_mult_ev,bfphase=phase)
def nextstats(win,p,e,d):
    if win is None:return {}
    q=win.assess(p,e,d)
    return q
def assess_tce(r):
    scope=lambda s:(s>=r.begin)&(s<=r.end)
    w,tau1=loadwin(r.tic)
    if not np.any(scope(w.sec)):return {}
    tr,_=loadwin(r.tic,scope)
    vl=loadwin(r.tic,lambda s:~scope(s))[0] if np.any(~scope(w.sec)) else None
    roots=[(r.period,r.time0bt)]
    if abs(r.tcet_period/r.period-1)<.01 and np.isfinite(r.tcet_time0bt):roots.insert(0,(r.tcet_period,r.tcet_time0bt))
    d0=r.duration/24.
    trial=[search_local(tr,p,e,d0,zprior=r.max_mult_ev) for p,e in roots]
    p,e,d,z,dep,k=max(trial,key=lambda s:s[3])
    opt=w.assess(p,e,d)
    val=nextstats(vl,p,e,d)
    rr=dict(tic=r.tic,per=p,epoch=e,dur=d,dr=d/(p**(1/3)*tau1),trz=z,trdep=dep*1.e6,train=len(np.unique(tr.sec)),test=0 if vl is None else len(np.unique(vl.sec)),vbase=0 if vl is None else (vl.t[-1]-vl.t[0]),rawper=r.period,rawtic=r.tceid)
    rr.update(opt)
    rr.update(prefixes(val,'v_','nsec_evt nlocal z ppm sigppm red local ln2 lppm nomax nosec chi'.split()))
    rr.update(companion(r.tic,p,e,d,dep*1.e6,z))
    secondary=w.assess(p,e+.5*p,d)
    rr['sz']=secondary.get('z',np.nan)
    rr['sl']=secondary.get('local',np.nan)
    # Measure control distributions off-phase, using the same width and period.
    dw=np.linspace(.014,.986,max(50,min(256,int(p/d*2))))
    dw=dw[(dw>1.55*d/p)&(dw<1-1.55*d/p)]
    t=(w.t-e)%p
    s=np.argsort(t)
    tmp=Window(t[s],w.y[s],w.w[s],w.sec[s])
    a,b=arr_box(tmp,p*dw,d)
    x=b/np.sqrt(np.maximum(a,1.))
    if len(x):
        rr.update(bg=mad(x),control_max=x.max(),control_min=x.min(),control_phase=dw[x.argmax()],control_std=np.std(x))
    return rr
def run(src='ranked',lo=0,hi=122):
    a=pd.read_csv(R/f'{src}.csv').iloc[lo:hi]
    out=[]
    for r in a.itertuples():
        try:
            if not (ROOT/f'{r.tic}.npz').exists():continue
            row=assess_tce(r)
            if not row:continue
            row['idx']=r.Index
            out.append(row)
        except Exception:print('ERROR',r.tic);traceback.print_exc()
    q=pd.DataFrame(out)
    q=q.merge(a[['tic','like','begin','end','model_snr','max_mult_ev','rad','mass','ditco_msky','dicco_msky','offset','centroid','impact','depth','prad']].reset_index().rename(columns={'index':'idx'}),on=['tic','idx'])
    q['credit']=q.local*.60+q.z*.40+q.v_z.fillna(0)*.50-np.maximum(0,q.control_max-4)*.7-np.maximum(0,q.red-1.4)*2-np.maximum(0,abs(q['diff'])-2.5).fillna(0)-np.maximum(0,q.offset-2.5).fillna(0)
    q.to_csv(R/f'prior_{src}_{lo}_{hi}.csv',index=False)
    print(len(q),len(q[q.bigger==0]),(q.v_z>3.).sum())
    print(q[q.bigger.fillna(0)==0].sort_values('credit',ascending=False)['idx tic per ppm dr trz test v_z z local sz bg control_max offset credit'.split()].head(24).round(3).to_string(index=False))
if __name__=='__main__':
    run(*([sys.argv[1],int(sys.argv[2]),int(sys.argv[3])] if len(sys.argv)>1 else []))
