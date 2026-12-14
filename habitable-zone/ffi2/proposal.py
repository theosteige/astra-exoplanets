"""Retest supplemental period proposals on the original combined discovery curves.
Both signs are retained. All reported clocks use the original discovery objective.
"""
from cross_scan import matched,side,CROSS
from diagnose import *
from collections import Counter
from evaluate import fields
def load_proposal(g,tag='scores'):
    return saved(g,'proposal_checks'if tag=='checks'else tag)
def refit(idx,w):
    g=list(w)[idx-1];r,ls=w[g]
    assert not Path(f'forecasts/{g}.json').exists()and not Path(f'reserve/{g}_attempt.json').exists()
    dst=Path('proposal_checks')/f'{g}.json.gz';dst.parent.mkdir(exist_ok=True)
    if dst.exists():return load_proposal(g,'checks')
    a=saved(g,'cross_checks');m=a['metrics'];orig=saved(g)
    _,meta,cs=load(g,w);adj,links=matched(r,cs);seeds=scored(r,adj,cap_extra=30)
    assert seeds==a['peaks']and links==a['projection']
    base=packed(data_for(cs));cache={};entries=[];idmap=[]
    for key,t in enumerate(a['tests']):
        seed=t['seed'];item=summary(r,cs,seed,arrays=base)
        if not item:continue
        item['opposite']=max([z['rank']for z in orig['peaks']if z['sign']==-seed['sign']]or[0.])
        for tag,mode,clean in [('unfiltered','combo',False),('ap','ap',True),('psf','psf',True)]:
            if tag not in cache:cache[tag]=data_for(load(g,w,mode,clean)[2])
            item[tag]=corroborate(item,cache[tag])
        entries.append(item);idmap.append(key)
    q=dict(metrics=orig['metrics'],tests=entries,selection='two-fold supplemental proposal and original reduction',cross_index=idmap)
    dump(q,dst);return q
def locate(args):
    w=jobs()
    for token in args:
        idx,j=map(int,token.split('.'));g=list(w)[idx-1];r,_=w[g]
        q=refit(idx,w);k=q['cross_index'].index(j);a=q['tests'][k];v=fields(g,r,q['metrics'],a,k)
        print('MATCH',idx,j,'baseline',f'{idx}.{k}',q['metrics']['tic'],*[round(v[t],4)for t in ['period','rp','flux','adjusted','adjdrop','adjsec','opposite','pred_test_z','merit']],v['flags'],flush=True)
if __name__=='__main__':locate(sys.argv[1:])
