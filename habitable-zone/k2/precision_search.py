"""Sign-symmetric K2 discovery search with overlapping reductions and blocked resets.

The three seed series use the same photons. Never add their likelihoods.
Scoring is deterministic triage only. No test visit or non-K2 series is used.
"""
import sys
from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd

from acquire import D, sha
from joint import shape, CAD
from search import phase
from shortlist import closest
from rescued_scan import run_one, quality
from rescued_compare import seq
from continuation_search import compare, runs
from reset_guard import all_windows
import precision_fetch as src
from precision_catalog import OUT
from nearby_catalog import pin

DEST=Path('findings/precision')
SEEDS=('FCOR','SFF','blend')


class Seed:
    def __init__(self,e,series):
        self.e=e
        self.series=series

    def curves(self,e):
        assert e==self.e
        yield from self.series


def combine(fcor,sff):
    """Normalize each archive to ppm before a fixed 0.7/0.3 weighted average."""
    if len(fcor)!=1 or len(sff)!=1:
        return []
    c,t,y,q=fcor[0]
    c2,u,z,q2=sff[0]
    assert c2==c and np.all(np.diff(t)>0) and np.all(np.diff(u)>0)
    if len(t)<250 or len(u)<250:
        return []
    j=np.clip(np.searchsorted(u,t),1,len(u)-1)
    j-=abs(t-u[j-1])<abs(t-u[j])
    include=abs(u[j]-t)<.0001
    if sum(include)<250:
        return []
    assert len(np.unique(j[include]))==sum(include)
    data=.70*y[include]+.30*z[j[include]]
    return [(c,t[include],data,dict(sha256=sha((q['sha256']+q2['sha256']).encode())))]


def save(name,records):
    frame=pd.DataFrame(records)
    table=frame.to_csv(index=False,float_format='%.10g',lineterminator='\n').encode()
    pin(DEST/(name+'.csv'),table)


def injection(r,curves):
    fcor=curves['FCOR']
    t=fcor[0][1]
    rng=np.random.default_rng(800000+r.epic)
    upper=min(39.,r.pem*.95)
    lower=max(r.prv*1.03,2.)
    if upper<=lower:
        return []
    per=np.exp(rng.uniform(np.log(lower),np.log(upper)))
    zero=t[0]+rng.random()*per
    duration=.84*r.dur_h/24.*(per/r.prg)**(1./3.)
    rad=1.45 if r.epic%2==0 else 2.15
    depth=1.e6*(rad/(109.076*r.r))**2
    results=[]
    for sign in (1,-1):
        for seed in ('FCOR','blend'):
            ls=[]
            for c,tt,y,m in curves[seed]:
                h=shape(phase(tt,per,zero),duration,.16)
                ls.append((c,tt,y-sign*depth*h,m))
            x=run_one(Seed(r.epic,ls),r)
            hits=[v for v in x['hits']if v['sign']==sign and abs(v['period']/per-1)<.003
                  and abs(float(phase(v['epoch'],per,zero)))<duration]
            accepted=any(q['v'] in hits for q in x['eval'])
            results.append(dict(epic=r.epic,sign=sign,seed=seed,period=per,epoch=zero,duration=duration,
                                radius=rad,depth=depth,recovered=bool(hits),reached_refit=accepted))
    return results


def positive(r,seed,x,refs):
    records=[]
    for t in refs:
        if int(t['epic'])!=r.epic or t['disposition']!='CONFIRMED' or t['default_flag']!='1' or not t['pl_orbper']:
            continue
        matches=[v for v in x['hits'] if abs(v['period']/float(t['pl_orbper'])-1.)<.003
                 and (not t['pl_tranmid'] or closest(v,t)[1]<v['duration'])]
        records.append(dict(epic=r.epic,seed=seed,name=t['pl_name'],period=float(t['pl_orbper']),
                            phase_known=bool(t['pl_tranmid']),dim=any(v['sign']>0 for v in matches),
                            bright=any(v['sign']<0 for v in matches)))
    return records


def grade(q,pair,g):
    """Gate obvious contradictions, then rank supported aliases by shared precision."""
    good=(.22<pair['rp']<=2.65 and pair['n']>=2 and q['hz']!='edge' and q['dr']<=1.35 and
          g['max_single']<=.79 and g['z1']>=3.5 and g['drop1']>=1.1 and
          pair['minimum']>=3.2 and pair['drop']>=1.4 and pair['worst_chi']<=6.0 and
          pair['FCOR_z']>=5.0 and q['score']>=2.75)
    rank=(.55*pair['score']+.25*q['score']+.20*(.55*g['z1']+.45*g['drop1'])
          -.20*max(0.,np.sqrt(g['chi1'])-1.5))
    return bool(good),float(rank)


def shortlist(all_rows):
    selected=[]
    for sign in (1,-1):
        for pair in (False,True):
            seen=set()
            ranked=sorted((r for r in all_rows if r['acceptable'] and r['sign']==sign and
                           (r['n']==2)==pair),key=lambda v:(-v['rating'],v['epic'],v['seed'],v['p']))
            for row in ranked:
                if row['epic'] in seen:
                    continue
                seen.add(row['epic'])
                selected.append(dict(order=len(seen),**row))
                if len(seen)>=15:
                    break
    return selected


def search():
    DEST.mkdir(exist_ok=True,parents=True)
    sample=src.roster()
    ledger=src.read_rows(OUT/'receipts.csv')
    receipts={int(z['epic']):z for z in ledger}
    assert len(ledger)==len(receipts)==len(sample) and set(sample)==set(receipts)
    refs=src.read_rows(D/'history.csv')
    inventory=[]
    controls=[]
    raw=[]
    tested=[]
    details=[]
    probes=[]
    for i,(e,r) in enumerate(sample.items()):
        if i%20==0:
            print('K2 only',i,len(sample),'tested',len(tested),flush=True)
        p,m=src.source(e,r.train[0])
        assert all(m[k]==receipts[e][k]for k in ('status','sha256','url'))
        if m['status']!='available':
            inventory.append(dict(epic=e,status=m['status']))
            continue
        curves={'FCOR':list(src.curves(e)), 'SFF':list(src.sff(e))}
        curves['blend']=combine(curves['FCOR'],curves['SFF'])
        meta=dict(epic=e,control=r.control,train=r.train[0],status='available')
        for k in SEEDS:
            meta['n_'+k]=sum(len(row[1])for row in curves[k])
        if min(meta['n_FCOR'],meta['n_SFF'])<250:
            meta['status']='insufficient shared reductions'
            inventory.append(meta)
            continue
        data=runs(src,e)
        sets={k:seq(curves[k])for k in ('FCOR','SFF')}
        for seed in SEEDS:
            x=run_one(Seed(e,curves[seed]),r)
            meta['hits_'+seed]=len(x['hits'])
            meta['evaluated_'+seed]=len(x['eval'])
            if r.control:
                controls.extend(positive(r,seed,x,refs))
                continue
            for b in x['eval']:
                v=b['v']
                q=quality(x,b)
                raw.append(dict(seed=seed,**q))
                g,events=all_windows(data,v)
                if not g:
                    continue
                rp=109.076*r.r*np.sqrt(max(g['depth1'],0.)*1.e-6)
                pair,ev=compare(sets,v,dict(rp=rp,flux=v['flux'],z1=g['z1']),r)
                if pair is None:
                    continue
                accept,score=grade(q,pair,g)
                a=dict(seed=seed,acceptable=accept,rating=score,**pair,base_score=q['score'],
                       hz=q['hz'],duration_ratio=q['dr'],guard_drop=g['drop1'],guard_chi=g['chi1'],
                       guard_ratio=g['ratio1'],worst_share=g['max_single'],severe=g['severe_flag'])
                tested.append(a)
                if accept:
                    details.extend(dict(seed=seed,**o)for o in ev)
        inventory.append(meta)
        if not r.control and e%7==0 and curves['blend']:
            probes.extend(injection(r,curves))
    selected=shortlist(tested)
    for file,rows in [('inventory',inventory),('controls',controls),('trials',raw),
                      ('tests',tested),('events',details),('leaders',selected),('injections',probes)]:
        save(file,rows)
    print('Status',Counter(r['status']for r in inventory),'trials',len(raw),'checks',len(tested),
          'leaders',Counter(r['sign']for r in selected),flush=True)
    for sign in (1,-1):
        for r in sorted((w for w in selected if w['sign']==sign),key=lambda v:-v['rating'])[:7]:
            print(sign,r['epic'],r['seed'],r['n'],*[round(r[k],3) for k in
                  ('p','rp','flux','FCOR_z','SFF_z','guard','drop','rating')],flush=True)


if __name__=='__main__':
    src.authorize(sys.argv[1])
    search()
