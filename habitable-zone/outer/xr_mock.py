"""D-only software and operating point checks. All axes use only the frozen D calendar."""
from xr_screen import *
MOCK=XR/'mock'
def inject(rows,periods,mass,sign,noise):
    rng=np.random.default_rng(70030+int(periods['164']));raw=defaultdict(list)
    systematic={}
    for r in rows:
        if r['role']!='D':continue
        h=r['host'];k=r['arm'];t=np.array([r['bjd']])
        y=0.
        for name,p in PLANETS[h].items():
            if p[1]is None:signal=np.sin(2.*np.pi*(t[0]-2457000.)/p[0]+.9)
            else:signal=orbital(t,p)[0]
            y+=p[-1]*signal
        P=periods[h];x=wave(t,P)[0]
        y+=mass*amp(h,P)*sign*(.6*x[0]+.8*x[1])
        y+=.55*np.cos(2.*np.pi*(t[0]-EPOCH)/ROT[h])
        z=(h,k,r['night'])
        if z not in systematic:systematic[z]=rng.normal()
        y+=noise*(.9*systematic[z]+.35*rng.normal())+dict(K=90.,J=-39.,A=18.,H=32700.)[k]
        proxy={name:float(rng.normal())for name in IND[k]}
        label=r['src']
        if k=='H':raw[label].append(dict(drs_bjd=t[0],drs_ccf_rvc=y/1.e3,drs_ccf_noise=.0008,drs_dvrms=.9,**proxy))
        else:raw[label].append(dict(Inst={'A':'apf','J':'j','K':'k'}[k],BJD=t[0],RVel=y,e_RVel=.9,**proxy))
    return raw
def rehearsal():
    rows=labels();out=[]
    for p,q in [(219.3,167.9),(282.5,226.1),(343.7,302.4),(476.5,403.8)]:
        P={'164':p,'994':q}
        for m,s in [(10.,.52),(3.,.52),(10.,1.7),(3.,1.7)]:
            for sign in (-1,1):
                store,_,_=reduce(inject(rows,P,m,sign,s));ctrl,ok=control(store)
                for h in ARM:
                    a=prepare(h,arms(store,h));w=wave(a.t,P[h])@np.array([.6,.8]);fix=aligned(a,w);g=grid(a);z=score(g)
                    idx=np.argmax(z);error=np.ptp(a.t)*abs(g.f[idx]-1./P[h])
                    pk=coef(a,P[h])
                    out.append(dict(host=h,period=P[h],mass=m,noise=s,sign=sign,controls=int(ok[h]),n=a.n,peak=1./g.f[idx],Qpeak=z[idx],Q=pk['Q'],signed_z=fix['z'],reverse=fix['reverse'],correct=int(fix['z']*sign>0.),offset=error,localized=int(error<1.)))
    return out
def runfull(n=4095,masked=False):
    periods={'164':223.7,'994':182.6}if masked else{'164':240.3,'994':225.7}
    rows=labels()
    store,_,_=reduce(inject(rows,periods,8.75,1,.28))
    out=screen(store,read_calendar(),n)
    return out
def read_calendar():
    return [dict(host=r['host'],role=r['role'],bjd=num(r['bjd']))for r in read(OUT/'night_masks.csv.gz')]
def prior_grid():
    out=[];rows=read_calendar()
    for h in ARM:
        a=NS(t=np.array([v['bjd']for v in rows if v['host']==h and v['role']=='D']),host=h)
        for p in np.geomspace(*BANDS[h][:2],400):
            mask=aliases(a,p);reason=' '.join(sorted(set(x['source']for x in mask if x['veto'])))
            out.append(dict(host=h,P=p,reason=reason,allowed=int(not reason),internal=int(any(x['internal']for x in mask))))
    return out
def run():
    checkspace();r=rehearsal()
    for m in (3.,10.):
        for s in (.52,1.7):
            a=[v for v in r if v['mass']==m and v['noise']==s]
            print(m,s,len(a),[sum(v[k]for v in a)for k in ('controls','correct','localized')],flush=True)
    if MOCK.exists():raise ValueError('advanced')
    checkspace();MOCK.mkdir();write(MOCK/'paired.csv',r);write(MOCK/'mask.csv.gz',prior_grid())
def full():
    checkspace()
    if not (MOCK/'paired.csv').exists()or(MOCK/'full.csv').exists():raise ValueError('advanced')
    v=runfull(65,True)
    if sum(bool(q['veto'])for q in v['verdict']if q['rank']==1)!=4:raise ValueError('masked tests')
    write(MOCK/'masked.csv',v['verdict']);t=runfull()
    for r in t['verdict']:
        if r['rank']==1:print(r['host'],r['track'],round(r['P'],3),round(r['Q'],3),r['failure'],flush=True)
    checkspace();write(MOCK/'full.csv',t['verdict']);write(MOCK/'controls.csv',t['controls'])
if __name__=='__main__':
    if sys.argv[1]=='paired':run()
    elif sys.argv[1]=='full':full()
    elif sys.argv[1]=='debug':
        out=runfull(65)
        print({k:len(x)for k,x in out.items()})
        for r in out['verdict']:
            if r['rank']==1:print(r['host'],r['track'],round(r['P'],3),round(r['Q'],3),r['failure'])
    else:raise ValueError('command')
