"""Time-censored, cadence-weighted search and signed sensitivity tests."""
from collections import defaultdict
import json,sys
import pandas as pd
from clean19_data import ROOT,check,groups,data,flatten,match,emit,sha,pin
from clean19_kernel import search
from clean19_score import passes,challenge
from block19_calibration import known,assess,measure,setup,inject
from blockchallenge import ensemble


def run(digest):
    check(digest)
    policy=json.loads((ROOT/'chosen.json').read_bytes())['policy']
    clocks=known()
    tables=defaultdict(list)
    comparisons={}
    for c,group in groups().items():
        obs=data(group)
        science={e:pair for e,(inv,pair)in obs.items()if group[e][0].role=='discovery'}
        baseline={e:[flatten(block)for block in pair]for e,pair in science.items()}
        profiles=None
        print('Campaign',c,'assigned',len(group),'science',len(science),flush=True)
        for e,(r,ordinal)in group.items():
            inv,arms=obs[e]
            peers={k:s for k,s in baseline.items()if k!=e}
            if r.role=='masked_control':
                donor,matched=match(arms,science)
                assert donor is not None and donor!=e
                subsets=[('native',arms),('added_gaps',matched)]
                comparisons[e]=dict(campaign=c,direction=donor,native_left=len(arms[0][0]),
                        native_right=len(arms[1][0]),matched_left=len(matched[0][0]),matched_right=len(matched[1][0]))
            else:
                subsets=[('discovery',arms)]
            for label,blocks in subsets:
                prior=baseline[e]if label=='discovery'else None
                hits,stats,model,clean=search(r,blocks,peers,inv,prior,policy)
                tables['correction'].extend(dict(epic=e,sample=label,**v)for v in model)
                tables['grid'].extend(dict(epic=e,sample=label,**v)for v in stats)
                tables['fold'].extend(dict(epic=e,sample=label,**v)for v in hits)
                if label!='discovery':
                    result=assess(r,blocks,hits,clocks)
                    tables['known'].extend(dict(sample=label,**v)for v in result)
                    continue
                for h in hits:
                    if not passes(h):continue
                    if profiles is None:
                        profiles=ensemble({str(i):obs[i]for i in science})
                    review,fits,details=challenge(r,h,blocks,clean,profiles)
                    tables['review'].append(review)
                    tables['fits'].extend(fits)
                    tables['events'].extend(details)
                    if review['review']:
                        print('Inspection',e,h['sign'],'period',h['period'],'epoch',h['epoch'],
                              'radius',review['radius'],'z',review['z_clean'],flush=True)
                if ordinal%11==0:
                    q=setup(r,inv,ordinal)
                    for sign in (1,-1):
                        x,_,_,_=search(r,inject(blocks,q,sign),peers,inv,None,policy)
                        m=measure(x,q['p'],q['e'],q['d'],sign)
                        prior=measure(hits,q['p'],q['e'],q['d'],sign)
                        tables['injection'].append(dict(**q,sign=sign,**m,prior_match=prior['recovered']))
    assert len(comparisons)==12 and len(tables['known'])==96 and len(tables['injection'])==44
    assert len(tables['correction'])==536
    tables['matched']=[dict(epic=e,**q)for e,q in comparisons.items()]
    hashes={}
    for name,recs in tables.items():
        frame=pd.DataFrame(recs)
        path=ROOT/(name+('.csv'if name in ('review','known','matched','injection')else '.csv.gz'))
        emit(path,frame);hashes[str(path)]=sha(path.read_bytes())
        print(name,len(recs),flush=True)
    doc=dict(plan=digest,choice=policy,products=hashes)
    pin(ROOT/'results.json',(json.dumps(doc,indent=2)+'\n').encode())


if __name__=='__main__':run(sys.argv[1])
