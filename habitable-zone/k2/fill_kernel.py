"""Grouped TESS discovery profiles with independent alternative reductions."""
import numpy as np
from relay_kernel import events,rank
from imaged_kernel import width,template
from imaged_events import local_fit
from fill_phot import clean,groups,block


def assess(parts,p,e,d,sign,cycles):
    records=[]
    for mode,s in enumerate(parts):
        for k,t,(v,w)in events(s,d,p,e,cycles if mode else 0):
            records.append(dict(mission='TESS'if mode else 'K2',cycle=k,tc=t,observable=w>0.,
               score=sign*v,weight=w,depth=sign*v/w if w>0. else np.nan))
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
    trials=set(range(int(np.ceil(delta/min(125.,1.1*r.pem))),1+int(np.floor(delta/(.88*r.prv)))))
    trials.update([center,2*center,3*center])
    if center%2==0:trials.add(center//2)
    for n in sorted(trials):
        alt=delta/n
        nominal=r.prv<=alt<=r.pem
        summary,records=assess(parts,alt,e,d,sg,n)
        yield dict(alias_cycles=n,alias_p=alt,original=n==center,nominal_hz=nominal,
            duration_ratio=d/width(r,alt),**summary)


def measurements(r,old,products,inj=None,full=True):
    q={'mix':clean(old['mix'],inj)}
    t=groups(products,'main',inj)
    if not t or q['mix']is None:return None,None
    joint=block(r,t)
    search={'main':[q['mix'],joint]}
    sources={'main':[[q['mix']],t]}
    if not full:return search,sources
    for mode,label in [('fcor','fc'),('sff','ss')]:
        extra=clean(old[label],inj)
        if extra is None:continue
        search[mode]=[extra,joint]
        sources[mode]=[[extra],t]
    alt=groups(products,'alternate',inj)
    if alt:
        search['alternate']=[q['mix'],block(r,alt)]
        sources['alternate']=[[q['mix']],alt]
    return search,sources


def inspect(h,views,sources,reset):
    p=h['period'];e=h['epoch'];d=h['duration'];sign=h['sign']
    reviews={};traces=[];stable=[]
    for mode,pair in views.items():
        stats,records=assess(pair,p,e,d,sign,h['cycles'])
        reviews[mode]=stats
        for row in records:
            k=row['mission']=='K2'
            t=row['tc']
            here=[s for s in sources[mode][int(not k)]if s.t[0]-.5*d<=t<=s.t[-1]+.5*d]
            row.update(mode=mode,within_visit=bool(here))
            traces.append(row)
            if not row['observable']:continue
            assert len(here)==1
            s=here[0]
            local=local_fit(s.t,s.y,s.cad,t,d,p,sign,[])
            row.update(sector=s.sec,cadence=s.cad)
            row.update({'local_'+key:value for key,value in local.items()})
            near=s.t[np.abs(s.t-t)<=d/2.+s.cad/2.]
            shape=template(near,p,t,d,s.cad)
            coverage=np.sum(shape)*s.cad/d
            core=int(sum(shape>.30))
            span=max(np.diff(np.r_[t-.5*d,s.t[abs(s.t-t)<.5*d],t+.5*d]))/s.cad
            offset=min(abs(reset-t),default=np.inf)if k else np.nan
            slow=s.cad>.015
            ok=((not k or offset>.5*d)and core>=(2 if slow else 3)and span<=2.6 and coverage>=.64)
            row.update(coverage=coverage,core=core,gap_cad=span,stable=bool(ok),reset_days=offset)
            if ok and mode=='main':stable.append(row)
    m=reviews['main']
    assert m['n']==h['n']and abs(m['z']-h['z'])<1.e-6
    value=0.;zk=0.;zt=0.
    if len({e['mission']for e in stable})==2:
        def score(events):
            a,b=np.array([(e['score'],e['weight'])for e in events]).T
            return a@b/np.linalg.norm(b)
        value=score(stable)
        zk=score([e for e in stable if e['mission']=='K2'])
        zt=score([e for e in stable if e['mission']=='TESS'])
    complete=len(views)==4
    ok=(h['review']and complete and m['spread']<=2.1 and abs(m['imbalance'])<=2.6 and
        min(reviews['fcor']['zk'],reviews['sff']['zk'])>=2. and reviews['alternate']['zt']>=1.65
        and h['area_radius']<=2.65 and value>=5. and min(zk,zt)>=1.8)
    data={name+'_'+key:value for name,stats in reviews.items()for key,value in stats.items()}
    data.update(reductions_complete=complete,stable_z=value,stable_k=zk,stable_t=zt,stable_events=len(stable),
        stress_pass=bool(ok))
    return data,traces,m
