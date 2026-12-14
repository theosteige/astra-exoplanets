"""Exploratory broad timing test using identical procedures at both flux signs."""
from gi_fit import *
from types import SimpleNamespace as NS
MIN=1440.
W=G/'wide'
def project_grid(b,centers,width,field='y',form=1):
    t=(b.t-b.t[0])*MIN/width;u=(centers-b.t[0])*MIN/width
    y=getattr(b,field);sig=b.sp if field=='y'else b.ss
    # Exact FWL projection of local box depth on affine baselines. Wings are
    # separated from contacts. Equal day scale across both flux signs.
    ix=[np.searchsorted(t,u+j)for j in (-1.62,-.65,-.5,.5,.65,1.62)]
    l,m,a,c,d,e=ix
    def moments(x):
        g=np.r_[0.,np.cumsum(x)]
        return g[c]-g[a],g[m]-g[l]+g[e]-g[d]
    n1=c-a;n0=m-l+e-d
    t1,t2=moments(t);r1,r2=moments(t*t);z1,z2=moments(y);u1,u2=moments(y*t)
    mu=(t1+t2)/np.maximum(1,n1+n0);rz=r1+r2-mu*(t1+t2)
    proj=(t1-n1*mu)/np.maximum(rz,1.e-15)
    w=n1-n1*n1/np.maximum(n0+n1,1)-proj*(t1-n1*mu)
    v=-(z1-n1*(z1+z2)/np.maximum(n1+n0,1)-proj*(u1+u2-mu*(z1+z2)))
    good=(m-l>=.26*width)&(e-d>=.26*width)&(n1>=.32*width)&(w>.12*width)
    scale=max(1.,robust(v[good]/np.sqrt(w[good]))/sig)if sum(good)>20 else 1.
    den=(sig*scale)**2
    out=np.column_stack([np.where(good,v/den,0.),np.where(good,w/den,0.)])
    return out,scale
def clean(sec,t,f,s,c):
    sel=np.isfinite(f+s+t)&(f>0.)&(s>0.)
    if np.sum(sel)<100:return
    t,f,s=t[sel],f[sel].astype(float),s[sel].astype(float)
    y=1.e6*(f/np.median(f)-1.);r=1.e6*(s/np.median(s)-1.)/np.clip(c,.1,1.)
    close=np.diff(t)<2.15/MIN
    if sum(close)<15:return
    sp,ss=[max(1.,robust(np.diff(u)[close])/math.sqrt(2.))for u in [y,r]]
    ok=np.ones(len(t),bool)
    for x,noise in [(y,sp),(r,ss)]:
        med=np.median(np.stack([np.roll(x,j)for j in [-2,-1,0,1,2]]),axis=0)
        bd=abs(x-med)>max(8.*noise,5000.);bd[:2]=bd[-2:]=False;ok&=~bd
    return NS(sec=sec,t=t[ok],y=y[ok],s=r[ok],sp=sp,ss=ss)
def trials(r,pieces):
    per,base,h0,lim=[float(r[k])for k in ['period','epoch_bjd','hours','days']];base-=2457000.;h0*=60.
    by=defaultdict(list)
    for b in pieces:
        start=b.t[0];end=b.t[-1]
        cycles=range(math.ceil((start-lim-base)/per),1+math.floor((end+lim-base)/per))
        if not cycles:continue
        ep=base+per*np.array(cycles)
        u=np.arange(b.t[0],b.t[-1],max(2.,min(9.,h0/25.))/MIN)
        if len(u)<50:continue
        for q in [.61,.82,.96]:
            w=q*h0;mat,scale=project_grid(b,u,w);good=mat[:,1]>0
            for n,tc in zip(cycles,ep):
                mask=(np.abs(u-tc)<lim)&good
                if np.count_nonzero(mask)<5:continue
                c=u[mask];a,wt=mat[mask].T
                for sign in [1,-1]:
                    z=sign*a/np.sqrt(wt);i=np.argmax(z)
                    by[n,sign].append(NS(b=b,when=c[i],tc=tc,cycle=n,sign=sign,depth=sign*a[i]/wt[i],score=z[i],scale=scale,w=w,profiles=len(z)))
    return by
def local(row,opt):
    b=opt.b;h=float(row['hours'])*60.;d=float(row['depth_ppm'])
    dt=(b.t-opt.when)*MIN
    q=block(dt,opt.sign*b.y,opt.sign*b.s,b.sp,b.ss,d,h,0.,3.0*h)
    if q is None:return
    axis=np.arange(-min(135.,.48*h),min(135.,.48*h)+.001,.25)
    f=np.clip(math.sqrt(d*1.e-6)*1.45+.02,.05,.31)
    spec=[(.50,.23),(.60,.39),(.65,.62),(.70,.17),(.72,.43),(.80,.16),(.83,.34),(.90,f),(.94,.26),(.99,f),(1.05,f),(1.09,.20)]
    ws=np.array([a*h for a,_ in spec]);ks=np.array([math.hypot(2.,a*b*h)for a,b in spec])
    assert np.all(ks<=ws)
    raw=project(q,np.tile(axis,len(ws)),np.repeat(ws,len(axis)),np.repeat(ks,len(axis))).reshape(6,len(ws),len(axis))
    if not np.any(raw[1]>0):return
    offset=(opt.when-opt.tc)*MIN
    return NS(sec=b.sec,cycle=opt.cycle,tc=opt.tc+2457000.,mat=raw,n=len(q.x),sp=q.sp,ss=q.ss,origin=offset,g=NS(axis=axis+offset,widths=ws,ing=ks))
def analyze(r,pieces,sign,cache):
    c=[];segments=[];exp=float(r['depth_ppm'])
    for (n,ss),v in sorted(cache.items()):
        if ss!=sign:continue
        best=max(v,key=lambda z:z.score)
        c.append(dict(id=r['id'],name=r['name'],cycle=n,sign=sign,sec=best.b.sec,box_z=best.score,box_depth=best.depth,box_btjd=best.when,box_width=best.w,red=best.scale,profiles=sum(q.profiles for q in v)))
        if best.score<3.5 or not .18*exp<best.depth<2.7*exp:continue
        seg=local(r,best)
        if seg is not None:segments.append(seg)
    if not segments:return c,[],None
    vals=[]
    for seg in segments:
        a,w=seg.mat[:2]
        s=(a>.0)*a/np.sqrt(np.maximum(w,1.e-15))
        k=np.argmax(s,axis=1);xx=np.arange(len(k));z=s[xx,k];d=a[xx,k]/np.maximum(w[xx,k],1.e-15)
        vals.append((k,z,d))
    power=np.sum([z*z for k,z,d in vals],axis=0)
    shape=np.argmax(power)
    depths=[d[shape]for k,z,d in vals if z[shape]>=4.5]
    depth=np.clip(np.median(depths),.3*exp,2.*exp)if depths else exp
    out=[]
    for seg,(k,z,d) in zip(segments,vals):
        center=seg.g.axis[k[shape]]
        mode=NS(shape=shape,width=seg.g.widths[shape],ingress=seg.g.ing[shape],shifts=[center],depth=depth)
        event=tt_fit.eventrows(r,seg.g,[seg],mode)
        if not event:continue
        x=event[0];x['sign']=sign;x['strict']=int(x['strict']and x['pz']>=6. and x['edge']>max(1.,1.2*x['err'])and abs(x['dt'])<=float(r['days'])*MIN)
        out.append(x)
    return c,out,(math.sqrt(power[shape]),mode.width,mode.ingress,depth,len(segments))
def run():
    vis,targets=full();tt_fit.read_cache=use;allchecks=[];events=[];fit=[];inv=[]
    for t,objs in targets.items():
        pieces=[x for y in tt_fit.get_group(t,vis)if (x:=clean(*y))is not None]
        for r in objs:
            if int(r['primary'])==0:continue
            cache=trials(r,pieces)
            def get(sign):
                cs,xs,v=analyze(r,pieces,sign,cache);allchecks.extend(cs)
                return xs,v or (0.,0.,0.,0.,0)
            xs,(p,w,k,d,n)=get(1);ys,(b,bw,bk,bd,bn)=get(-1)
            ok=[x for x in xs if x['strict']];br=[x for x in ys if x['strict']]
            good=bool(len(ok)>=3 and len(ok)>len(br) and p>1.25*b and .25*float(r['depth_ppm'])<=d<=2.05*float(r['depth_ppm']))
            rec=dict(**r,nevents=len(cache)//2,z=p,bright=b,dep=d,width=w,ingress=k,recover=int(good),measured=len(xs),strict=len(ok),negative=len(br),neg_depth=bd,neg_width=bw,neg_ingress=bk)
            fit.append(rec);events.extend(xs);inv.extend(ys)
            print(r['id'],r['name'],len(cache)//2,n,bn,round(p,2),round(b,2),len(ok),len(br),good,flush=True)
    W.mkdir(exist_ok=True)
    write(W/'both_signs.csv.gz',allchecks);write(W/'inverted.csv.gz',inv)
    tables(W,fit,events)
if __name__=='__main__':run()
