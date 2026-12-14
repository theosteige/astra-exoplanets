"""Enumerate integer-cycle aliases, independent of astrophysical sign.
Recompute phase-locked contrasts on undetrended PDC and SAP with two
baseline lengths. Search centers agree to the nearest 120 s bin.
"""
from mt_search import *
from me_filter import setup
def build(tic):
    stars,files,blocks,controls=info();banks={}
    for r in files[tic]:
        doc,(t,fl,sa)=unpack(r)
        keep=np.ones(len(t),bool)
        for label,p,e,h in blocks[tic]:keep&=abs(phase(t,e,p/2.))>.80*h/24.
        if tic=='92226327':
            xx=next(v for v in controls if v['obj']=='LHS 1140 c')
            keep&=abs(phase(t,float(xx['epoch_bjd']),float(xx['period'])))>1.2*float(xx['hour'])/24.
        if keep.sum()<300:continue
        b=setup(t[keep],fl[keep],sa[keep])
        b.tc=b.ref+b.x;b.crowd=min(1.,max(.25,float(doc.get('crowd')or 1.)));b.sector=int(r['sector'])
        banks[b.sector]=b
    return banks
def profile(b,h):
    nb=round(h*.87*30.);w=nb/720.;cc=b.cc
    def window(l,r):
        i=np.searchsorted(b.x,cc+l*w);j=np.searchsorted(b.x,cc+r*w)
        n=j-i;v=1./np.maximum(n,1)
        return n,(b.st[j]-b.st[i])*v,(b.p.sy[j]-b.p.sy[i])*v,(b.s.sy[j]-b.s.sy[i])*v
    n0,x0,yp,ys=window(-.5,.5)
    fields=[]
    for edge in (.68,1.35):
        nl,xl,pl,sl=window(-edge-1.,-edge);nr,xr,pr,sr=window(edge,edge+1.)
        g=(n0>=.65*nb)&(nl>=.55*nb)&(nr>=.55*nb)&(xl<x0)&(xr>x0)
        a=np.where(g,(xr-x0)/np.maximum(xr-xl,.5*w),.5)
        geom=np.sqrt(1./np.maximum(n0,1)+a*a/np.maximum(nl,1)+(1.-a)**2/np.maximum(nr,1))
        for i,(l,c,r,sig,crowd)in enumerate(((pl,yp,pr,b.p.sigma,1.),(sl,ys,sr,b.s.sigma,b.crowd))):
            if edge>1. and i==1:continue
            dep=a*l+(1.-a)*r-c
            s=max(sig,mad(dep[g]/geom[g])if sum(g)>=50 else np.inf)
            power=np.where(g,crowd/(s*geom),0.)
            fields.extend([power,power*dep/crowd])
    return np.column_stack(fields)
def aliases(v,star):
    a=float(v['first']);b=float(v['last']);h=float(v['hour'])
    tau=.07563*float(star['rad'])*float(star['mass'])**(-1./3.)
    lo=max(float(star['pin']),(h/24./(1.31*tau))**3)
    hi=min(float(star['pout']),(h/24./(.34*tau))**3)
    if not hi>lo or b<=a:return np.array([],int),np.array([])
    k=np.arange(max(1,math.ceil((b-a)/hi)),math.floor((b-a)/lo)+1,dtype=int)
    return k,(b-a)/k
def occurrence(ref,per,b):
    first=np.ceil((b.ref-ref)/per).astype(int)
    last=np.floor((b.tc[-1]-ref)/per).astype(int)
    n=np.maximum(0,last-first+1)
    ii=np.repeat(np.arange(len(ref)),n)
    if not len(ii):return ii,ii,ii
    nn=first[ii]+np.arange(len(ii))-(np.cumsum(n)-n)[ii]
    ix=np.rint((ref[ii]+nn*per[ii]-b.ref)*720.).astype(int)
    return ii,nn,ix
def metrics(n,idx,power,z):
    total=lambda v:np.bincount(idx,weights=v,minlength=n)
    w=power**2;D=z*power
    W=total(w);num=total(D);Y=total(z*z)
    err=1./np.sqrt(np.maximum(W,1.e-27))
    avg=num*err
    k=total(power>0)
    maxw=np.zeros(n);np.maximum.at(maxw,idx,w)
    worst=np.zeros(n);np.minimum.at(worst,idx,z)
    loo=np.zeros(n)+1.e9
    np.minimum.at(loo,idx,(num[idx]-D)/np.sqrt(np.maximum(1.e-27,W[idx]-w)))
    return dict(n=k,z=avg,depth=avg*err,err=err,loo=loo,dom=maxw*err**2,n2=total(z>=2.),n3=total(z>=3.),chi=np.maximum(0.,Y-avg**2)/np.maximum(1,k-1),worst=worst)
def evaluate(tic,banks,h,candidates):
    star=info()[0][tic];rows=[];seen=set()
    for j,v in candidates:
        k,p=aliases(v,star)
        for num,period in zip(k,p):
            key=(v['sign'],round(float(v['first'])*720.),round(float(v['last'])*720.),int(num))
            if key in seen:continue
            seen.add(key);rows.append((j,float(v['first']),period,int(v['sign']),int(num)))
    if not rows:return [],0
    js,epoch,per,sign,num=np.array(rows).T
    full=[];ids=[];ns=[];secs=[]
    for sec,b in banks.items():
        ix,nn,ticks=occurrence(epoch,per,b)
        if not len(ix):continue
        tab=profile(b,h)
        full.append(tab[ticks]);ids.extend(ix);ns.extend(nn);secs.extend(np.full_like(ix,sec))
    if not full:return [],len(rows)
    arr=np.concatenate(full)
    i=np.array(ids);n=len(rows)
    models=[metrics(n,i,arr[:,j],arr[:,j+1]*sign[i])for j in (0,2,4)]
    p,s,f=models
    z=np.minimum.reduce([v['z'] for v in models])
    loo=np.minimum.reduce([v['loo']for v in models])
    dom=np.maximum.reduce([v['dom']for v in models])
    chi=np.maximum.reduce([v['chi']for v in models])
    worst=np.minimum.reduce([v['worst']for v in models])
    rad=109.076*float(star['rad'])*np.sqrt(np.maximum(0.,p['depth'])*1.e-6)
    prior=(p['n']>=2)&(p['z']>=5.)&(z>=3.9)&(p['loo']>=2.5)&(loo>=1.9)&(dom<.83)&(p['n2']>=2)&(p['chi']<6.)&(rad<=2.65)
    if tic=='92226327':prior|=(abs(per-24.73723)<.0004)&(sign==1)&(p['z']>10.)
    ok=prior&(z>=5.4)&(p['z']>=5.9)&(loo>=3.25)&(dom<.72)&(worst>-3.5)&(chi<4.5)&(rad<=2.50)
    rank=.65*z+.35*loo+.12*np.minimum(p['n2'],5.)-.50*np.maximum(0.,np.sqrt(chi)-1.)
    out=[]
    for k in np.flatnonzero(prior):
        rr=dict(tic=tic,field=star['field'],seed=int(js[k]),sign=int(sign[k]),epoch=float(epoch[k]),period=float(per[k]),hour=h,alias=int(num[k]),rproxy=float(rad[k]),quality=int(ok[k]),score=float(rank[k]),zmin=float(z[k]),loomin=float(loo[k]),worst=float(worst[k]),maxchi=float(chi[k]))
        for prefix,a in zip(('p','s','f'),models):
            for key,y in a.items():rr[prefix+'_'+key]=float(y[k])
        out.append(rr)
    return out,n
def star_review(t):
    bank=build(t)
    hits=json.loads(gzip.decompress((MT/'peaks'/(t+'.json.gz')).read_bytes()))['peaks'];out=[];total=0
    for h in sorted(set(v['hour']for v in hits)):
        subset=[(i,x)for i,x in enumerate(hits)if x['hour']==h]
        rows,n=evaluate(t,bank,h,subset);out+=rows;total+=n
    return dict(tic=t,attempts=total,rows=sorted(out,key=lambda r:-r['score']))
def run():
    out=[];stats=[];allstars=info()[0]
    for j,t in enumerate(['92226327']+[v for v in allstars if v not in CAL]):
        if not (MT/'peaks'/(t+'.json.gz')).exists():continue
        f=MT/'alias'/(t+'.json.gz');free()
        if f.exists():a=json.loads(gzip.decompress(f.read_bytes()))
        else:
            a=star_review(t);put(f,gzip.compress((json.dumps(a,separators=(',',':'),allow_nan=False)+'\n').encode(),mtime=0))
        out.extend(a['rows']);stats.append(dict(tic=t,attempts=a['attempts'],retained=len(a['rows'])))
        print(j,t,a['attempts'],len(a['rows']),[(x['sign'],round(x['period'],6),round(x['zmin'],2))for x in a['rows'][:1]],flush=True)
    dump('alias.csv.gz',out);dump('alias_stats.csv',stats)
    q=[r for r in out if r['quality']and r['tic']not in CAL]
    print('retained',len(out),'trials',sum(r['attempts']for r in stats),Counter(r['sign']for r in q),flush=True)
    print('control',[(round(q['period'],6),q['hour'],round(q['zmin'],1))for q in out if q['tic']=='92226327'and abs(q['period']-24.73723)<.0004 and q['sign']==1][:5],flush=True)
if __name__=='__main__':run()
