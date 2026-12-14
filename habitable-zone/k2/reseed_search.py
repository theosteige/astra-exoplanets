"""Exploratory, discovery-only K2 matched-filter search. No retrieval path here."""
import sys,time,json,gzip
import numpy as np
import pandas as pd
from reseed_data import roster,authorize,data,FOLD,DEST,pin,sha,stamp
from reseed_kernel import shape,phase,search,nested,events,reduce,CAD,scale
from coherent_search import controls,matches


def persist(filename,rows):
    f=FOLD/filename
    b=pd.DataFrame(rows).to_csv(index=False,lineterminator='\n',float_format='%.12g').encode()
    if filename.endswith('.gz'):b=gzip.compress(b,compresslevel=6,mtime=0)
    pin(f,b)


def observed(raw,mode='PDC',inject=None):
    return {c:nested(x,mode,inject[c]if inject else None)for c,x in raw.items()}


def anchors(hits):
    for v in hits:
        v['first']=v['epoch'];v['last']=v['epoch']+v['period']*v['cycles']


def inject(r,raw,iteration):
    rng=np.random.default_rng(3900+r.epic)
    lo,hi=max(3.,.97*r.prv),min(122.,1.02*r.pem)
    p=np.exp(rng.uniform(np.log(lo),np.log(hi)))
    tc=np.nanmin(raw[5]['TIME'])+rng.uniform(.1,p)
    d=r.dur_h/24.*(p/r.prg)**(1./3.)*rng.uniform(.62,.98)
    goal=(8.,10.,12.)[iteration%3]
    inputs={};info=[]
    for c,x in raw.items():
        t=x['TIME'];y=x['PDCSAP_FLUX']
        ok=np.isfinite(t+y)&(y>0.)&((x['SAP_QUALITY']&1130799)==0)
        if ok.sum()<130:return [dict(epic=r.epic,goal=goal,p=p,tc=tc,d=d,sign=sg,available=False)for sg in (1,-1)]
        m=t[ok];z=y[ok]/np.median(y[ok])*1.e6
        noise=max(12.,scale(np.diff(z)[np.diff(m)<.0307])/np.sqrt(2.))
        inputs[c]=shape(phase(t,p,tc),d)
        info.append(np.linalg.norm(inputs[c][ok])/noise)
    depth=min(13000.,goal/max(1.e-12,np.linalg.norm(info)))
    results=[]
    for sg in (1,-1):
        injections={c:sg*depth*v for c,v in inputs.items()}
        hits,_=search(r,observed(raw,inject=injections))
        anchors(hits)
        exact=[v for v in hits if v['sign']==sg and matches(v,p,tc,d)]
        results.append(dict(epic=r.epic,goal=goal,p=p,tc=tc,d=d,sign=sg,available=True,depth=depth,
                     ideal5=depth*info[0],ideal18=depth*info[1],match=bool(exact),
                     rank=min((z['rank']for z in exact),default=None)))
    return results


def score(r,hit,sets,old):
    periods=old[(old.epic==r.epic)&(old.sign==hit['sign'])]
    flags=[]
    for t in periods.itertuples():
        if matches(hit,t.p,t.first,max(t.duration,hit['duration'])):flags.append(t.source)
    out={k:hit[k]for k in ['sign','events','rank','rating','first','period','duration','cycles','flux','dr','radius']}
    out.update(epic=r.epic,tid=r.tid,earlier='|'.join(sorted(set(flags))))
    details=[];test={}
    for key,obs in sets.items():
        rows=events(obs,hit)
        test[key]=reduce(rows)
        out.update({key+'_'+k:v for k,v in test[key].items()})
        details.extend(dict(epic=r.epic,sign=hit['sign'],group=hit['events'],rank=hit['rank'],mode=key,**row)for row in rows)
    a,b,c,d=[test[k]for k in ('PDC','SAP','bare','clean')]
    out['rp']=r.r*109.076*np.sqrt(1.e-6*max(0.,a['depth']))
    physical=.2<=out['rp']<=2.68 and .93*r.prv<=hit['period']<=1.04*r.pem and .32<=hit['dr']<=1.31
    signal=a['both']and a['z']>=5.35 and min(a['z5'],a['z18'])>=1.82 and a['drop']>=1.78
    shape_ok=abs(a['odd'])<3.4 and a['scatter']<=2.35 and a['core']<3.5 and a['wings']<6.5 and a['worst']>=1.2
    checks=(b['both']and b['z']>=2.10 and min(b['z5'],b['z18'])>-.20 and c['both']and c['z']>=2.45 and
             .31*a['depth']<=b['depth']<=2.70*a['depth'] and .35*a['depth']<=c['depth']<=2.25*a['depth']and
             (not d['both']or d['z']>=1.30))
    metric=.52*a['z']+.19*min(9.,b['z'])+.12*min(9.,c['z'])+.17*a['drop']-.88*max(0.,a['scatter']-1.15)
    out.update(physical=physical,signal=signal,consistency=shape_ok,reductions=checks,metric=metric,
               passed=bool(physical and signal and shape_ok and checks))
    return out,details


def main(seal):
    roster_=authorize(seal)
    old=pd.read_csv(DEST/'earlier_surveys.csv.gz')
    candidates=[];grid=[];known=[];injections=[];checks=[];detail=[];best=[];counts=[]
    start=time.monotonic()
    for k,r in enumerate(roster_.values()):
        raw=data(r.epic)
        train=observed(raw)
        hits,activity=search(r,train)
        anchors(hits)
        candidates+=[dict(epic=r.epic,control=r.control,**v)for v in hits]
        grid+=[dict(epic=r.epic,**v)for v in activity]
        if r.control:
            known+=controls(r,hits)
        else:
            if k%5==0:injections+=inject(r,raw,k)
            methods={'PDC':train}
            for mode in ('SAP','bare','clean'):methods[mode]=observed(raw,mode)
            leaders={}
            for v in hits:
                if not (.135<=v['radius']<=3.15)or v['rank']>12:continue
                evaluation,points=score(r,v,methods,old)
                checks.append(evaluation);detail+=points
                if not evaluation['passed']:continue
                label=(v['sign'],v['events'])
                if label not in leaders or evaluation['metric']>leaders[label]['metric']:leaders[label]=evaluation
            best+=list(leaders.values())
        for camp,q in train.items():
            counts.append(dict(epic=r.epic,campaign=camp,segments=q.requested,fit=len(q.pieces),
                  typical_sigma=np.median([s.sigma for _,_,s in q.pieces])if q.pieces else None,
                  eligible=bool(activity),hits=len(hits)))
        if (k+1)%4==0 or k==0 or k+1==len(roster_):
            print(k+1,r.epic,len(candidates),len(checks),len(best),round(time.monotonic()-start,1),flush=True)
    for name,rows in [('inventory.csv',counts),('trials.csv.gz',candidates),('grid.csv',grid),('known.csv',known),
            ('injections.csv',injections),('tests.csv.gz',checks),('events.csv.gz',detail),('leaders.csv',best)]:
        persist(name,rows)
    log={p.name:sha(p.read_bytes())for p in sorted(FOLD.iterdir())if p.is_file() and p.name in
         {'inventory.csv','trials.csv.gz','grid.csv','known.csv','injections.csv','tests.csv.gz','events.csv.gz',
          'leaders.csv','restored.json','release.txt'}}
    assert len(log)==10
    pin(FOLD/'scan.json',(json.dumps(dict(lock=seal,files=log),indent=2)+'\n').encode())
    print('SHA-256',sha((FOLD/'scan.json').read_bytes()))


if __name__=='__main__':main(sys.argv[1])
