"""Run the predeclared masked, signed search on the additional directions."""
from collections import defaultdict
import json,sys,argparse
from pathlib import Path
import numpy as np
import pandas as pd
from extended19_data import NEW,RESULTS,authorize,catalog,groups,get,masked,read,emit,pin,sha
from extended19_calibration import sensitivity,known
from block19_kernel import centers
from clean19_data import flatten,match
from clean19_kernel import search,CAD,mad
from clean19_score import passes,challenge
from blockchallenge import ensemble
from cleanedge import local


def surface(e,h,blocks,clean,tag):
    p,d,epoch=h['period'],h['duration'],h['epoch']
    labels=dict(epic=e,sign=h['sign'],rank=h['rank'],sample=tag)
    rows=[]
    for side,(t,y),c in zip('LR',blocks,clean,strict=True):
        for tc in centers(t[0],t[-1],p,epoch):
            for mode,flux in [('original',y),('corrected',c[1])]:
                sigma=max(10.,mad(np.diff(flux)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
                for width,degree in ((3.75,1),(5.,1),(4.,2)):
                    q=local(t,flux,tc,d,sigma,degree,width)
                    key=dict(**labels,side=side,model=mode,width=width,degree=degree,center=tc)
                    if q is None:
                        rows.append(dict(**key,valid=False));continue
                    rows.append(dict(**key,valid=True,truncated=min(q['n_before'],q['n_after'])<3,
                                     signed_z=q['z']*h['sign'],**q))
    return rows


def run(digest):
    authorize(digest)
    tables=defaultdict(list);clocks=read(NEW/'clocks.csv')
    for c,g in groups().items():
        print('Campaign',c,'records',len(g),flush=True)
        obs={}
        for e,r in g.items():
            inv,arms=masked(e)
            tables['inventory'].append(dict(**inv,source=r.stage,ordinal=r.ordinal))
            if inv['complete'] and min(len(t)for t,_ in arms)>130:obs[e]=(inv,arms)
            else:print('Insufficient coverage',e,flush=True)
        science={e:pair for e,(inv,pair)in obs.items() if g[e].role=='discovery'}
        baseline={e:[flatten(block)for block in pair]for e,pair in science.items()}
        profiles=None
        for e,(inv,arms)in obs.items():
            r=g[e]
            peers={k:v for k,v in baseline.items()if k!=e}
            if r.role=='masked_control':
                donor,matched=match(arms,science)
                subsets=[('native',arms)]
                combined=dict(epic=e,campaign=c,donor=donor,native_left=len(arms[0][0]),native_right=len(arms[1][0]))
                if donor is not None:
                    assert donor in science and donor!=e
                    subsets.append(('added_gaps',matched))
                    combined.update(matched_left=len(matched[0][0]),matched_right=len(matched[1][0]))
                tables['matched'].append(combined)
            else:subsets=[('discovery',arms)]
            for label,blocks in subsets:
                data=baseline.get(e)
                hits,stats,model,clean=search(r,blocks,peers,inv,data,'balanced')
                for table,rows in [('correction',model),('grid',stats),('fold',hits)]:
                    tables[table].extend(dict(epic=e,sample=label,**v)for v in rows)
                if label!='discovery':
                    controls=known(r,blocks,hits,clocks)
                    tables['known'].extend(dict(sample=label,**q)for q in controls)
                    for i,v in enumerate(controls[::2]):
                        h=dict(period=v['p'],duration=v['d'],epoch=v['e'],sign=1,rank=i+1)
                        tables['edge_controls'].extend(surface(e,h,blocks,clean,label))
                    continue
                for h in hits:
                    if not passes(h):continue
                    if profiles is None:profiles=ensemble({str(i):obs[i]for i in science})
                    review,fits,details=challenge(r,h,blocks,clean,profiles)
                    tables['review'].append(review)
                    tables['fits'].extend(fits)
                    tables['events'].extend(details)
                    if review['supported']:
                        tables['edge'].extend(surface(e,h,blocks,clean,label))
                    if review['review']:
                        print('Inspect',e,h['sign'],h['period'],h['epoch'],review['radius'],review['z_clean'],flush=True)
                tables['injection'].extend(sensitivity(r,inv,blocks,peers,hits))
    assert len(tables['inventory'])==847
    record={}
    for k,values in tables.items():
        frame=pd.DataFrame(values)
        out=RESULTS/(k+('.csv'if k in ('known','matched','injection')else '.csv.gz'))
        emit(out,frame)
        record[str(out)]=sha(out.read_bytes())
        print(k,len(frame),flush=True)
    pin(RESULTS/'results.json',(json.dumps(dict(plan=digest,products=record),indent=2)+'\n').encode())


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('digest')
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument('--restore',action='store_true')
    group.add_argument('--metadata',action='store_true')
    group.add_argument('--offline',action='store_true')
    a=ap.parse_args()
    if a.offline:run(a.digest)
    else:
        authorize(a.digest,a.restore)
        print('Catalog',len(catalog()))
        if a.restore:
            for e in catalog():get(e)
