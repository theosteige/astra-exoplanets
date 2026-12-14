"""One signed K2 and TESS discovery run. Preserve both signs and failed controls."""
from pathlib import Path
import sys,json
import numpy as np
import pandas as pd
from imaged_kernel import template,CAD,TESS,width,prepare,locate,search,phase
from imaged_access import PLAN,RESULTS,authorize,legacy,tess,control,allocation,read,emit,save,sha

LABEL={'z5':'z_k2','z18':'z_tess','n5':'n_k2','n18':'n_tess'}


def ppm(y):return (y/np.median(y)-1.)*1.e6


def source(r,alt=False):
    parts=[(*legacy(int(r.epic)),CAD)]
    for k in map(int,r.main.split()):
        (t,p,s,n),metadata=tess(int(r.tid),k)
        parts.append((t,ppm(s if alt else p),TESS))
    return parts


def catalog(r):
    p=read(PLAN/'planets.csv.gz')
    for s in p[p.epic==r.epic].itertuples():
        if np.isfinite(s.pl_orbper)and np.isfinite(s.pl_tranmid)and s.pl_orbper>0.:
            d=s.pl_trandur/24. if np.isfinite(s.pl_trandur)and s.pl_trandur>0. else width(r,s.pl_orbper)
            yield s.pl_name,s.pl_orbper,s.pl_tranmid-2454833.,d


def clean(parts,blocks,event=None):
    rows=[]
    for j,(t,y,dt)in enumerate(parts):
        if event is not None:
            p,e,d,depth=event
            y=y-depth*template(t,p,e,d,dt)
        z=prepare(t,y,dt,blocks)
        if z is None:raise ValueError('Visit failed the fixed sample minimum')
        rows.append(z)
    return rows


def signed(parts,p,e,d,meta):
    normal=locate(parts,p,e,d)
    reversed_flux=[type(u)(**{**u.__dict__,'y':-u.y})for u in parts]
    inverse=locate(reversed_flux,p,e,d)
    assert normal['n']==inverse['n']and abs(normal['z']+inverse['z'])<1.e-6
    return [dict(**meta,sign=sg,period=p,bkjd=e,duration=d,**q)for sg,q in ((1,normal),(-1,inverse))]


def positives(root):
    catalog=read(PLAN/'controls.csv')
    scores=[]
    for tic,star in catalog.groupby('tic'):
        pieces=[(t,ppm(y),TESS)for k,(t,y,s,n)in control(root,int(tic))]
        parts=clean(pieces,[])
        for r in star.itertuples():
            scores+=signed(parts,r.pl_orbper,r.pl_tranmid-2454833.,r.pl_trandur/24.,
                     dict(tic=tic,name=r.pl_name,visits=len(pieces)))
    emit(RESULTS/'known.csv',pd.DataFrame(scores))
    print('Published centers',[(s['name'],round(s['z'],2))for s in scores if s['sign']==1],flush=True)


def select_injection(r,cleaned):
    # Use times only. Avoid sampling noise to choose injection parameters.
    rng=np.random.default_rng(int(r.epic))
    for k in range(768):
        p=rng.uniform(max(r.prv*1.08,7.),min(86.,1.5*r.prg))
        e=cleaned[0].t[0]+rng.uniform(.6,p)
        d=.86*width(r,p)
        c=np.array([np.sum(abs(phase(a.t,p,e))<.42*d)for a in cleaned])
        if c[0]>=3 and sum(c[1:])>=7:return p,e,d,k
    raise ValueError('No timed injection opportunity')


def one(r,stage='native'):
    parts=source(r);clocks=list(catalog(r));blocked=[m[1:]for m in clocks]
    key=dict(epic=r.epic,tid=r.tid,role=r.role)
    clean0=clean(parts,blocked)
    rec=[];counts=[];tests=[];checks=[];prior=[]
    if stage=='native':
        hits,grid=search(r,clean0[:1],clean0[1:])
        for q in grid:counts.append(dict(**key,**q))
        for q in hits:rec.append(dict(**key,**q))
        print('Native',r.epic,len(hits),sum(q['review']for q in hits if q['sign']==1),
              sum(q['review']for q in hits if q['sign']==-1),flush=True)
        unmasked=clean(parts,[])
        for name,p,e,d in clocks:
            for label,pieces in [('K2',unmasked[:1]),('TESS',unmasked[1:])]:
                prior+=signed(pieces,p,e,d,dict(epic=r.epic,tid=r.tid,name=name,part=label))
        for label,pieces in [('unmasked',unmasked),('sap',clean(source(r,True),blocked))]:
            for q in hits:
                if q['order']>5 and not q['review']:continue
                vals={}
                for j,comparison in [('k2',pieces[:1]),('te',pieces[1:])]:
                    a=locate(comparison,q['period'],q['epoch'],q['duration'])
                    vals.update({j+'_'+k:v for k,v in a.items()})
                checks.append(dict(**key,method=label,sign=q['sign'],period=q['period'],epoch=q['epoch'],**vals))
    else:
        p,e,d,k=select_injection(r,clean0)
        for radius in (1.6,2.5):
            for sign in (1,-1):
                depth=sign*1.e6*(radius/(109.076*r.r))**2/(1.+r.blend)
                inj=clean(parts,blocked,(p,e,d,depth))
                matched=locate(inj,p,e,d)
                nominal=locate(clean0,p,e,d)
                blind=(r.role=='primary' and radius==(1.6 if r.epic=='248432941'else 2.5))
                hits=[]
                if blind:
                    h,trial=search(r,inj[:1],inj[1:])
                    stop=inj[-1].t[-1]
                    hits=[a for a in h if a['sign']==sign and abs(a['period']-p)<.003*p and
                             abs(phase(e,a['period'],a['epoch']))<.65*d and
                             abs(phase(e+round((stop-e)/p)*p,a['period'],a['epoch']))<.65*d]
                tests.append(dict(**key,period=p,epoch=e,duration=d,k=k,radius=radius,depth=depth,sign=sign,
                             fixed_z=sign*matched['z'],fixed_n=matched['n'],before=sign*nominal['z'],blind=blind,
                             recovered=bool(hits)if blind else None,review=any(a['review']for a in hits)if blind else None,
                             best_z=max([a['z']for a in hits],default=np.nan)))
        print('Injected',r.epic,[(s['sign'],s['recovered'])for s in tests if s['blind']],flush=True)
    return rec,counts,tests,checks,prior


def run(digest,root,stage):
    authorize(digest)
    if stage=='controls':positives(root);return
    stars=read(PLAN/'sample.csv')
    assert len(stars)==12
    outputs=[[]for _ in range(5)]
    for r in stars.itertuples():
        for group,items in zip(outputs,one(r,stage)):group.extend(items)
    for name,rows in zip(('scores.csv.gz','grid.csv','injection.csv','checks.csv.gz','inner.csv'),outputs):
        if rows:emit(RESULTS/name,pd.DataFrame(rows).rename(columns=LABEL))


if __name__=='__main__':
    assert len(sys.argv)==4 and sys.argv[2]in ('controls','native','inject')
    run(sys.argv[1],Path(sys.argv[3]),sys.argv[2])
