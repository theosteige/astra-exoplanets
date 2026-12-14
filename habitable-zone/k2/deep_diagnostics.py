"""Fixed score challenges for both signs from the signed K2 discovery inventory."""
from types import SimpleNamespace as NS
import numpy as np
from astropy.timeseries import LombScargle
from joint import win,shape
from deep_kernel import CAD,build,phase,mad,template,scale

def summary(rows):
    if not rows:return dict(n=0,z=0.,drop=0.,drop2=0.,chi=np.inf,depth=np.nan,error=np.inf,odd=np.nan,strong=0)
    a=np.array([r['info']for r in rows]);b=a*np.array([r['depth']for r in rows])
    odd=np.array([r['cycle']%2!=0 for r in rows]);z=b/np.sqrt(a)
    D=b.sum()/a.sum()
    ordered=np.argsort(-z)
    def less(m):
        j=ordered[m:]
        return b[j].sum()/np.sqrt(a[j].sum())if len(j)else 0.
    delta=(b[odd].sum()/a[odd].sum()-b[~odd].sum()/a[~odd].sum())/np.sqrt(1./a[odd].sum()+1./a[~odd].sum())if odd.any()and (~odd).any()else np.nan
    return dict(n=len(a),z=D*np.sqrt(a.sum()),drop=less(1),drop2=less(2),chi=np.sum((b-D*a)**2/a)/max(1,len(a)-1),depth=D,
               error=1./np.sqrt(a.sum()),odd=delta,strong=int((z>=1.5).sum()))

def events(cases,v,deg=1,width=3.9):
    p,e,d=v['period'],v['epoch'],v['duration'];sign=v['sign']
    out=[]
    for c,s in cases.items():
        t=s.t
        for cycle in range(int(np.ceil((t[0]-e)/p)),int(np.floor((t[-1]-e)/p))+1):
            tc=e+cycle*p
            w=win(t,s.y,s.sig,tc,d,deg,width)
            if w is None:continue
            h=shape(w.x,d,ramp=.135)
            cover=h.sum()*CAD/d;info=h@w.K@h
            if cover<.49 or info<1.e-18:continue
            dep=-sign*(h@w.ky)/info
            core=(d+CAD)*.5
            j=np.flatnonzero((t>=tc-.40-core)&(t<=tc+.15+core))
            flanks=abs(t[j]-tc)>core
            q=np.where(flanks|((s.y[j]*sign)>0.),abs(s.y[j])/s.sig,0.)
            high=np.max(q,initial=0.)
            out.append(dict(campaign=c,cycle=cycle,tc=tc,info=info,depth=dep,z=dep*np.sqrt(info),cover=cover,
                 share=(h*h).max()/(h@h),white=w.sig,red=w.red,flank=high,gap=float(np.min(abs(s.raw.reset-tc),initial=100.))))
    return out

def protect(t,v):return abs(phase(t,v['period'],v['epoch']))>.90*v['duration']+.5*CAD

def periodograms(records,v):
    p=v['period'];d=v['duration']
    out=[]
    for c,x in records.items():
        use=protect(x.t,v);t=x.t[use]
        if len(t)<100:continue
        for version,y in [('untreated',x.f[use]),('short',x.filtered[use])]:
            r=y-np.median(y);r=np.clip(r,-5.*mad(r),5.*mad(r))
            f,z=LombScargle(t,r).autopower(minimum_frequency=.025,maximum_frequency=5.5,samples_per_peak=7,method='fast')
            i=np.argmax(z);peak=f[i]
            k=np.clip(np.rint(f*p),1.,1000.).astype(int)
            pherr=abs(f-k/p)*np.ptp(t)
            near=pherr<.18
            imax=np.argmax(np.where(near,z,-np.inf))
            out.append(dict(campaign=c,data=version,peak=peak,power=z[i],period_peak=1./peak,
                    ratio_peak=peak*p,highest_near_power=z[imax]if near.any()else 0.,highest_near_n=k[imax],
                    highest_near_drift=pherr[imax],peak_drift=pherr[i]))
    return out

def annotate(cases,v):
    p,e,d=v['period'],v['epoch'],v['duration']
    streams={c:s.raw for c,s in cases.items()}
    for c,t in streams.items():t.filtered=cases[c].y
    train={c:build(t,protect=protect(t.t,v))for c,t in streams.items()}
    plain={c:build(t,mode='plain',protect=protect(t.t,v))for c,t in streams.items()}
    channels={'search':cases,'protected':train,'without_rotation':plain}
    for mode in ('fc','ss'):
        channels[mode]={c:build(t,mode=mode,protect=protect(t.t,v))for c,t in streams.items()}
    cols={}
    points=[]
    def save(tag,rows):
        points.extend(dict(stream=tag,**a)for a in rows)
        q=summary(rows)
        cols.update({tag+'_'+k:value for k,value in q.items()})
    for key,g in channels.items():
        rows=events(g,v)
        save(key,rows)
        if key=='protected':
            save('quiet',[a for a in rows if a['flank']<6.])
            save('steady',[a for a in rows if a['flank']<6. and a['gap']>.5*(d+CAD)])
            save('quad',events(g,v,2,4.55))
            for c in g:save('campaign'+str(c),[a for a in rows if a['campaign']==c])
            # Test half-period interleaving and the other sign at the primary.
            save('secondary',events(g,dict(v,epoch=e+.5*p)))
    ls=periodograms(streams,v)
    risk=max([float(x['highest_near_power'])for x in ls]+[0.])
    unstable=max([abs(x)if np.isfinite(x)else 0. for x in (cols[k+'_odd']for k in ('protected','fc','ss'))])
    ep=dict(near_power=risk,odd_max=unstable)
    # A rotation subharmonic can reproduce all residues. Test every eligible
    # residue for the strongest risk period, limited to 18-fold divisions.
    if risk>=.018:
        tr=max(ls,key=lambda a:a['highest_near_power']);m=int(tr['highest_near_n'])
    else:m=1
    if not(2<=m<=18)or p/m<3.3*d:m=1
    alt=[]
    for j in range(1,m):
        q=summary(events(channels['fc'],dict(v,epoch=e+j*p/m)))
        alt.append(dict(m=m,j=j,**q))
    zs=[x['z']for x in alt]
    ep.update(divisor=m,residue_max=max(zs,default=0.),residue_median=np.median(zs)if zs else 0.,
             residue_strong=sum(1 for z in zs if z>=3.))
    cols.update(ep)
    return cols,points,ls,alt

def screening(r,v,cols):
    radius=r.r*109.076*np.sqrt(max(0.,cols['protected_depth']*1.e-6))
    p=v['period']
    numerator=min(cols['search_z'],cols['protected_z'],.68*cols['fc_z']+.32*cols['ss_z'])
    robust=min(cols['protected_z'],cols['quad_z']+.8,cols['quiet_z']+.8)
    rating=.55*numerator+.27*robust+.18*cols['protected_drop']-max(0.,cols['odd_max']-2.)*.45
    train=r.train
    C=min(cols['campaign'+str(c)+'_z']for c in train)
    observed=cols['protected_n']>=3 and cols['fc_n']>=3 and cols['ss_n']>=3
    support=cols['protected_drop']>=3.3 and cols['protected_strong']>=2 and C>1.8
    corroborated=cols['fc_z']>=3.7 and cols['ss_z']>=2.1 and cols['quiet_z']>=3.8 and cols['quad_z']>=2.6
    credible=(cols['protected_chi']<=3.6 and cols['odd_max']<=3.3 and cols['residue_median']<2.5 and cols['residue_strong']<=2)
    hz=r.prv<=p<=r.pem;clean=(.32<=radius<=2.65 and .34<v['duration_ratio']<1.38)
    strongest=observed and support and corroborated and credible and clean and hz and rating>=5.15
    return dict(screen=bool(strongest),combined=rating,R=radius,optimistic=hz,conservative=r.prg<=p<=r.pmg,
       observed=bool(observed),shape=bool(clean),support=bool(support),corroborated=bool(corroborated),credible=bool(credible),
       flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)),visit_min=C)

def match(v,p,e,d):
    return abs(v['period']/p-1.)<.003 and max(abs(phase(v[t],p,e))for t in ('first','last'))<.65*d

def proposed(t,r,k):
    # Draw per-direction injection at one of three physical radii. Do not
    # condition on the actual visibility of the generated transit.
    rng=np.random.default_rng(109000000+r.epic)
    p=np.exp(rng.uniform(np.log(max(2.6,r.prv)),np.log(min(68. if len(r.train)>1 else 46.,r.pem))))
    e=t+rng.uniform(0.,p)
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-rng.uniform(0.,.92)**2)/24.
    rad=(1.,1.6,2.5)[k%3]
    depth=1.e6*(rad/(109.076*r.r))**2
    return p,e,d,rad,depth
