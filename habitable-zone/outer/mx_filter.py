"""Variable-cadence full-frame contrast and masked two-minute replication."""
from me_filter import *
from me_experiment import group,report,rank
from mx_tess import guard,load,ET,TR,put,write,gzip,getcsv,sys
def clip_prior(t,prior):
    keep=np.ones(len(t),bool)
    # Remove the known primary and possible secondary. TCE model parameters
    # here are public metadata. Their absence is not a constraint on companions.
    for row in prior:
        p=float(row['period']);t0=float(row['time0bt'])+2457000.
        half=.80*float(row['duration'])/24.
        k=p/2.
        keep&=abs((t-t0+.5*k)%k-.5*k)>half
    return keep
def width_response(h,sg,width,cad):
    dur=h*np.linspace(.82+.18/17,1.18-.18/17,17)[:,None,None]
    kernel=(cad/3600.)*((np.arange(17)+.5)/17.-.5)[None,None,:]
    def average(lo,hi):
        t=(lo+(hi-lo)*(np.arange(48)+.5)/48.)*width
        dt=t[None,:,None]+kernel
        z=ndtr((dt+.5*dur)/sg)-ndtr((dt-.5*dur)/sg)
        return z.mean()
    return max(.01,average(-.5,.5)-average(1.,2.))
def broad(b,nb,method,cad):
    w=nb/DAY;cc=b.cc;data=getattr(b,method);ne=nb*120./cad
    def window(l,r):
        i=np.searchsorted(b.x,cc+l*w);j=np.searchsorted(b.x,cc+r*w)
        n=j-i;v=1./np.maximum(n,1)
        return n,(b.st[j]-b.st[i])*v,(data.sy[j]-data.sy[i])*v
    n0,x0,y0=window(-.5,.5);nl,xl,yl=window(-2.,-1.);nr,xr,yr=window(1.,2.)
    g=(n0>=max(2,.70*ne))&(nl>=max(2,.60*ne))&(nr>=max(2,.60*ne))&(xl<x0)&(xr>x0)
    alpha=np.where(g,(xr-x0)/np.maximum(xr-xl,.5*w),.5)
    depth=alpha*yl+(1.-alpha)*yr-y0
    geom=np.sqrt(1./np.maximum(n0,1)+alpha**2/np.maximum(nl,1)+(1.-alpha)**2/np.maximum(nr,1))
    systematic=spread(depth[g]/geom[g])if sum(g)>=50 else np.inf
    s=max(systematic,data.sigma)
    wt=np.where(g,1./(s*geom)**2,0.)
    return SimpleNamespace(d=np.where(g,depth,0.),w=wt,n=n0)
def ffi_segment(b,m,plans,collectors,permute=True):
    cad=int(round(float(m['cadence'])*86400.))
    assert cad in (200,600,1800)
    off=shifts(m['tic'],m['sector'],b.n)if permute else np.zeros(1,int)
    jobs=[];events=[]
    for r in plans:
        tic=r['tic'];which=r['which'];s=int(r['sign']);h=float(r['hour'])
        for phase in [0.,.5]:
            for k,tc,sg,nb in ephemerides(r,m,phase):
                nb=max(nb,math.ceil(cad/60.))
                center=int(round((tc-b.ref)*DAY))
                ok=sg<=.70*h and 0<=center<b.n
                record=dict(which=which,tic=tic,sector=m['sector'],phase=phase,cycle=k,BJD_TDB=tc,sigma_h=sg,hours=nb/30.,inside=int(0<=center<b.n),precise=int(sg<=.70*h),alpha=width_response(h,sg,nb/30.,cad)if ok else 0.,p_d=0.,p_w=0.,p_z=0.,s_d=0.,s_w=0.,s_z=0.,n=0)
                events.append(record)
                if ok:jobs.append((nb,which,phase,center,s,record))
    for nb in sorted(set(v[0]for v in jobs)):
        for mode in ['p','s']:
            fm=broad(b,nb,mode,cad)
            for width,which,phase,center,s,rec in jobs:
                if width!=nb:continue
                A=rec['alpha'];w=fm.w[center]*A*A;d=fm.d[center]*s/A
                rec.update({mode+'_d':d,mode+'_w':w,mode+'_z':d*math.sqrt(w)})
                rec['n']=int(fm.n[center])
                if mode=='p' and phase==0.:
                    idx=(center+off)%b.n
                    add(collectors[which],fm.w[idx]*(A*A),fm.d[idx]*s/A)
    return events
def trial(code):
    lock,files=guard(code)
    forecasts=getcsv('extra/forecast.csv')
    byid=group(forecasts);data=group(files);masks=group(getcsv('extra/masks.csv'))
    if set(byid)!=set(data):raise ValueError('incomplete observations')
    tests=sum(r['role']=='prospective'for r in forecasts)
    if tests!=60:raise ValueError('family size')
    events=[];saved={};maxs=np.zeros(NROT);masklog=[]
    for t,rs in byid.items():
        use=rs[0]['role']=='prospective'
        if any(r['role']!=rs[0]['role']for r in rs+data[t]):raise ValueError('role conflict')
        a={r['which']:accum(1+NROT if use else 1)for r in rs}
        for req in data[t]:
            m,raw=load(req);keep=clip_prior(raw[0],masks[t])
            x=tuple(v[keep]for v in raw)
            b=setup(*x);masklog.append(dict(tic=t,sector=m['sector'],prior=len(masks[t]),mode=m['mode'],quality=len(keep),remaining=int(sum(keep))))
            if b is None:continue
            fn=ffi_segment if m['mode']=='qlp'else segment
            ev=fn(b,m,rs,a,permute=use)
            events.extend(ev)
        for k,item in a.items():
            scores=outcome(item)
            if use:
                np.maximum(maxs,scores[1:],out=maxs)
                saved[k]=(scores[0],rank(scores[0],scores[1:]))
            else:saved[k]=(scores[0],1.)
        print(t,rs[0]['role'],len(rs),len(data[t]),len(events),flush=True)
    combined=np.maximum(maxs,np.frombuffer(gzip.decompress((TR/'family.f8.gz').read_bytes()),dtype='<f8'))
    indexed=group(events,'which')
    out=[]
    for r in forecasts:
        k=r['which'];val,empirical=saved[k]
        x=report(r,indexed[k],val,empirical,combined,226)
        x.update(mode=data[r['tic']][0]['mode'],blend=int(r['tic']in ('440109718','189576909')),alias=int(k in {'EX025','EX034','EX043'}))
        if x['blend']and x['status']in ('repeat','mirror repeat'):x['status']='blended '+x['status']
        out.append(x)
    old=[v for v in getcsv('test/outcomes.csv')if v['role']=='prospective'];recheck=[]
    for r in old:
        recheck.append(dict(which=r['which'],bonf_p=min(1.,float(r['raw_p'])*226.),family_p=rank(float(r['statistic']),combined)))
    write('extra_test/outcomes.csv',out);write('extra_test/events.csv.gz',events)
    write('extra_test/masklog.csv',masklog);write('extra_test/first_combined.csv',recheck)
    put(ET/'combined.f8.gz',gzip.compress(combined.astype('<f8').tobytes(),mtime=0))
    print('statuses',Counter((x['sign'],x['status'])for x in out),flush=True)
    for mode in ['prospective','retrospective']:
        for x in sorted([x for x in out if x['role']==mode],key=lambda r:-r['z'])[:8]:
            print(x['which'],x['tic'],x['status'],x['sign'],round(float(x['period']),6),x['n'],x['n3'],round(x['z'],2),round(x['sap_z'],2),round(x['depth_ratio'],2),x['bonf_p'],x['family_p'],flush=True)
if __name__=='__main__':trial(sys.argv[1])
