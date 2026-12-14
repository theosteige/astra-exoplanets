"""Integer-cycle search for one K2 and one TESS campaign on both signs."""
import numpy as np
from imaged_kernel import CAD,TESS,WIDTHS,phase,STEP,width,profile,template,prepare,FIELDS,locate,same
from peer_kernel import strict,prune


def indexed(s,d):
    if not hasattr(s,'cache'):s.cache={}
    if d not in s.cache:s.cache[d]=profile(s,d)[1]
    return s.cache[d]


def events(s,d,p,e,cycles=0):
    h=indexed(s,d)
    mid=s.t[0]+.5*STEP*(len(h)-1)
    center=e+cycles*p
    i0=(center-mid)/STEP+.5*(len(h)-1)
    delta=p/STEP
    k0=int(np.ceil((-.5-i0)/delta))
    k1=int(np.floor((len(h)-.5-i0)/delta))
    for k in range(k0,k1+1):
        i=int(np.floor(i0+delta*k+.5))
        if 0<=i<len(h):yield k+cycles,center+k*p,h[i]


def rank(r,parts):
    assert len(parts)==2
    candidates=[];grids=[]
    for scale in WIDTHS:
        d=max(1.5*CAD,scale*width(r,r.prg))
        lo=max(4.,.88*r.prv,r.prg*(scale/1.42)**3)
        hi=min(105.,1.10*r.pem,r.prg*(scale/.30)**3)
        if hi<=lo:continue
        args=[]
        for s in parts:
            v=indexed(s,d)
            assert v.flags.c_contiguous
            args.extend([v.ctypes.data,len(v),s.t[0]+.5*STEP*(len(v)-1)])
        keep=26;out=np.zeros((4*keep,len(FIELDS)),float);cnt=np.zeros(3,float)
        f=strict()(*args,STEP,d,lo,hi,keep,out.ctypes.data,cnt.ctypes.data)
        assert f==1
        grids.append(dict(duration=d,lo=lo,hi=hi,tiles=int(cnt[0]),pairs=int(cnt[1]),tested=int(cnt[2])))
        for row in out[out[:,0]>0.]:
            h=dict(zip(FIELDS,row));p=h['period']
            for k in ('sign','cycles','n','n5','n18','strong'):h[k]=int(h[k])
            ratio=d/width(r,p)
            radius=109.076*r.r*np.sqrt(h['depth']*1.e-6*(1.+r.blend))
            pair=h['n']==2
            review=(h['z']>=(7.75 if pair else 7.25)and h['z5']>=(5.5 if pair else 2.75)and
                  h['z18']>=(4.25 if pair else 2.75)and h['drop']>=3.25 and h['weakest']>=-1.5 and
                  h['chi']<=2.25 and abs(h['odd'])<3.15 and .34<=ratio<=1.33 and radius<=2.70 and
                  .94*r.prv<=p<=1.06*r.pem)
            h.update(review=bool(review),ratio=ratio,area_radius=radius,inside=bool(r.prv<=p<=r.pem),
              flux=r.lum/((p/365.256)**(4./3.)*r.mass**(2./3.)))
            candidates.append(h)
    return prune(candidates),grids


def assess(parts,p,e,d,sign,cycles):
    records=[]
    for mode,s in enumerate(parts):
        for k,t,(v,w)in events(s,d,p,e,cycles if mode else 0):
            inside=abs(s.t-t)<.5*d
            support=int(sum(inside))
            span=np.max(np.diff(np.r_[t-.5*d,s.t[inside],t+.5*d]))/s.cad
            records.append(dict(mission='TESS'if mode else 'K2',cycle=k,tc=t,observable=w>0.,
               score=sign*v,weight=w,depth=sign*v/w if w>0. else np.nan,core=support,gap_cad=span))
    m=[a for a in records if a['observable']]
    out=dict(n=len(m),depth=np.nan,z=0.,spread=np.nan,drop=0.,zk=0.,zt=0.,n_k=0,n_t=0,weak=np.nan,
             t_k=np.nan,t_t=np.nan,d_k=np.nan,d_t=np.nan,s_k=np.nan,s_t=np.nan,imbalance=np.nan)
    if not m:return out,records
    z=np.array([s['score']for s in m]);w=np.array([s['weight']for s in m])
    k=np.array([s['mission']=='K2'for s in m])
    num=w@z;den=w@w;depth=num/den
    out.update(z=num/np.sqrt(den),depth=depth,spread=np.linalg.norm(z-w*depth)/np.sqrt(max(len(w)-1,1)),
               drop=min((num-z*w)/np.sqrt(np.maximum(den-w*w,1.e-19)))if len(w)>1 else 0.,weak=min(z))
    for a,mask in [('k',k),('t',~k)]:
        out['n_'+a]=int(sum(mask))
        if not np.any(mask):continue
        val=z[mask]@w[mask];weight=np.linalg.norm(w[mask])
        out['z'+a]=val/weight
        out['d_'+a]=val/weight**2
        out['s_'+a]=1./weight
        out['t_'+a]=m[int(np.argmax(np.where(mask,z,-np.inf)))]['tc']
    if k.any()and not k.all():out['imbalance']=(out['d_k']-out['d_t'])/np.hypot(out['s_k'],out['s_t'])
    return out,records


def alias_grid(r,parts,h,measured):
    e=measured['t_k'];delta=measured['t_t']-e
    p=h['period'];d=h['duration'];sg=h['sign']
    center=int(np.rint(delta/p))
    assert center>0 and abs(center*p-delta)<1.e-6
    trials=set(range(int(np.ceil(delta/min(105.,1.1*r.pem))),1+int(np.floor(delta/(.88*r.prv)))))
    trials.update([center,2*center,3*center])
    if center%2==0:trials.add(center//2)
    for n in sorted(trials):
        alt=delta/n
        nominal=r.prv<=alt<=r.pem
        summary,records=assess(parts,alt,e,d,sg,n)
        yield dict(alias_cycles=n,alias_p=alt,original=n==center,nominal_hz=nominal,
            duration_ratio=d/width(r,alt),**summary)


def stress(h,views,reset):
    p=h['period'];e=h['epoch'];d=h['duration'];sg=h['sign']
    labels={};traces=[]
    for k,g in views.items():
        result,records=assess(g,p,e,d,sg,h['cycles'])
        labels[k]=result
        traces.extend([dict(mode=k,**row)for row in records])
    main=labels['main']
    assert main['n']==h['n']and abs(main['z']-h['z'])<1.e-6
    keep=[]
    for row in traces:
        if row['mode']!='main'or not row['observable']:continue
        k=row['mission']=='K2'
        offset=min(abs(reset-row['tc']),default=np.inf)if k else np.nan
        clean=((not k or offset>.5*d)and row['core']>=(3 if k else 6)and row['gap_cad']<=2.85)
        row['reset_days']=offset;row['stable']=clean
        if clean:keep.append(row)
    stable=0.
    if len({a['mission']for a in keep})==2:
        z,w=np.array([(a['score'],a['weight'])for a in keep]).T
        stable=z@w/np.linalg.norm(w)
    ok=(h['review'] and min(labels['fcor']['zk'],labels['sff']['zk'])>=2. and labels['sap']['zt']>=1.75
       and abs(main['imbalance'])<=2.6 and main['spread']<=2.1 and stable>=5. and h['area_radius']<=2.65)
    summary={k+'_'+name:value for k,item in labels.items()for name,value in item.items()}
    summary.update(stable_z=stable,stress_pass=bool(ok))
    return summary,traces,main
