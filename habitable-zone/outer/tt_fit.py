"""Timing profiles for exploratory TESS transit clocks, with raw and affine diagnostics."""
from tt_curves import *
def template(g,ev):
    wmin=max(3,int(np.ceil(.53*len(ev))))
    ks=np.array([a.cycle for a in ev]);size=max(1.,np.ptp(ks)/2.)
    x=(ks-(ks[0]+ks[-1])*.5)/size
    n=len(g.axis);center=n//2;delta=g.axis[1]-g.axis[0]
    a=np.stack([v.mat[0:2]for v in ev],axis=1);idx=np.arange(len(ks))[:,None]
    best=-1.e9;reverse=-1.e9;plus=None
    mx=min(.45*g.h0,60.,.68*g.axis[-1]);slopes=np.linspace(-mx,mx,min(31,max(9,2*int(mx/2.)+1)))
    for slope in slopes:
        shift=np.rint(slope*x/delta).astype(int);j=shift[:,None]+np.arange(n)
        valid=(j>=0)&(j<n);j=np.clip(j,0,n-1)
        U=a[0][idx,:,j];W=a[1][idx,:,j]
        # Advanced indexing yields epoch, grid point, width.
        u=np.sum(U*valid[:,:,None],axis=0);w=np.sum(W*valid[:,:,None],axis=0)
        good=np.sum((W>0.)&valid[:,:,None],axis=0)>=wmin
        score=u/np.sqrt(np.maximum(w,1.e-40))
        positive=np.where(good,score,-1.e10);neg=np.where(good,-score,-1.e10)
        reverse=max(reverse,np.max(neg));k0,shape=np.unravel_index(np.argmax(positive),positive.shape)
        if positive[k0,shape]>best:
            best=float(positive[k0,shape]);plus=NS(center=g.axis[k0],slope=float(slope),shape=shape,depth=u[k0,shape]/max(w[k0,shape],1.e-40),z=best,shifts=g.axis[k0]+x*slope)
    if plus is None:return
    plus.reverse=reverse;plus.width=float(g.widths[plus.shape]);plus.ingress=float(g.ing[plus.shape])
    return plus
def posterior(v,g,tmpl,base,ch):
    # Fixed mean, 20% Gaussian depth scatter common to all timings. Relative
    # likelihood includes the segment-specific local continuum projection.
    u,w=v.mat[ch:ch+2,tmpl.shape];mu=tmpl.depth
    floor=1./max(80.,.20*mu)**2
    score=.5*(u+floor*mu)**2/(w+floor)-.5*np.log1p(w/floor)
    span=min(max(.40*tmpl.width,17.),76.)
    ok=(w>0.)&(abs(g.axis-base)<span)
    if sum(ok)<12:return
    a=np.where(ok,score,-1.e99);peak=int(np.argmax(a));z=u[peak]/math.sqrt(w[peak])
    times=g.axis[ok];p=np.exp(np.minimum(0.,a[ok]-a[peak]));p/=p.sum()
    med=np.sum(times*p);std=math.sqrt(np.dot((times-med)**2,p))
    lo,hi=np.interp([.158655254,.841344746],np.cumsum(p)-.5*p,times)
    # Curvature can be too optimistic when ingress and egress disagree. Use
    # most of the full posterior scatter plus a modest numerical safety floor.
    err=max(.4,.5*(hi-lo),.9*std)
    dt=med;shift=g.axis[peak]
    edge=min(shift-min(times),max(times)-shift)
    return NS(dt=dt,sig=err,depth=u[peak]/w[peak],z=z,edge=edge,shift=shift,range=span)
def eventrows(r,g,ev,model):
    out=[]
    for k,v in enumerate(ev):
        base=model.shifts[k]
        p,s,a=[posterior(v,g,model,base,i)for i in [0,2,4]]
        if any(x is None for x in [p,s,a]):continue
        spread=max(1.,p.sig,s.sig,a.sig)
        use=(p.z>=3.0 and p.sig<.18*model.width and p.edge>=max(.8,p.sig*.85)and .32*model.depth<p.depth<1.85*model.depth and abs(p.dt-p.shift)<max(2.,1.25*p.sig))
        strict=bool(use and s.z>=2.5 and a.z>=2.6 and s.edge>=s.sig*.7 and a.edge>=a.sig*.7 and abs(p.dt-s.dt)<max(2.5,1.8*max(s.sig,p.sig))and abs(p.dt-a.dt)<max(2.5,1.8*max(a.sig,p.sig)))
        out.append(dict(id=r['id'],tic=r['tic'],name=r['name'],status=r['status'],sec=v.sec,cycle=v.cycle,predicted=v.tc,
               tt_bjd=v.tc+p.dt/1440.,nominal_min=base,dt=p.dt,err=p.sig,depth=p.depth,pz=p.z,peak=p.shift,edge=p.edge,
               sap_dt=s.dt,sap_err=s.sig,sap_dep=s.depth,sap_z=s.z,lin_dt=a.dt,lin_err=a.sig,lin_z=a.z,sp=v.sp,ss=v.ss,n=v.n,
               valid=int(use),strict=int(strict)))
    return out
def get_group(t,visits):
    seq=[]
    for r in visits[t]:
        m,(a,y,s)=read_cache(r)
        seq.append((int(m['sector']),a,y,s,float(r['crowd'])))
    return sorted(seq,key=lambda x:x[0])
def process(t,visits,targets):
    seq=get_group(t,visits)
    out=[];table=[]
    for row in targets[t]:
        g,ev=events(row,seq,targets[t])
        good=False;tt=[];mode=None;z=reverse=ratio=0.
        if len(ev)>=3:mode=template(g,ev)
        if mode is not None:
            ratio=mode.depth/float(row['depth_ppm']);z=mode.z;reverse=mode.reverse
            good=bool(z>=6.5 and z>1.15*reverse and .24<ratio<2.25)
            if good:tt=eventrows(row,g,ev,mode)
        out.append(dict(**row,nsectors=len(seq),nevents=len(ev),z=z,bright=reverse,dep_ratio=ratio,
            dep=mode.depth if mode else 0.,width=mode.width if mode else 0.,ing=mode.ingress if mode else 0.,
            offset=mode.center if mode else 0.,slope=mode.slope if mode else 0.,recover=int(good),measured=len(tt),
            valid=sum(v['valid']for v in tt),strict=sum(v['strict']for v in tt),
            precision=np.median([v['err']for v in tt if v['strict']])if any(v['strict']for v in tt)else ''))
        table.extend(tt)
    return out,table
def groups():
    prior=verify(CODE);receipts=gzrows(V/'all.csv.gz')
    allowed={(r['tic'],r['sector']):r for r in prior}
    visits=defaultdict(list);targets=defaultdict(list)
    assert len(receipts)==len(allowed)
    for a in receipts:
        k=(a['tic'],a['sector']);r=allowed.pop(k);assert r['archive_sha256']==a['archive_sha256']
        if int(a['n'])>0:
            meta=json.loads(path(r).with_suffix('.json').read_bytes())
            assert meta['array_sha256']==a['array_sha256']
            visits[a['tic']].append(r)
    for q in read(V/'objects.csv'):targets[q['tic']].append(q)
    return visits,targets
def run(only=None):
    visits,targets=groups();summary=[];rows=[]
    for t,bb in targets.items():
        if only and t not in only:continue
        a,b=process(t,visits,targets);summary.extend(a);rows.extend(b)
        print(t,[(v['id'],v['name'],v['nevents'],round(v['z'],2),round(v['bright'],1),v['valid'],v['strict'],round(float(v['precision']or 0),1))for v in a],flush=True)
    if only:return
    write(V/'fits.csv',summary);write(V/'events.csv.gz',rows)
    print('fitted',len(summary),'recorded',len(rows),'strong',sum(v['valid']for v in rows),'robust',sum(v['strict']for v in rows),flush=True)
if __name__=='__main__':run(set(sys.argv[1:]))
