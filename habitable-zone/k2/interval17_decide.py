"""An immutable signed decision on two decoded return visits, or explicitly empty results."""
import numpy as np
import math
from interval17_guard import TARGET,R,S,rows,blob,pin
from interval17_controls import OFF,OUT,meta,emit,empirical
from interval17_plan import models,ALPHA,FAMILY,STRESS,ALL,CAD,expected
from interval17_score import prep,evaluate,shifted,local
from interval17_shuffle import score
def phases(s,q):
    sgn=[];grids=[];stamps=[];phot=[];reference=None
    for j in OFF:
        v=evaluate(s,q,offset=shifted(q,j));g=v[0][1]
        trial=0
        if j==0:reference=v
        for (r,events),_ in v:
            sgn.append(dict(epic=q.epic,phase=j,offset=shifted(q,j),**r))
            if j==0:
                for n,l in zip(q.cycles,events):
                    phot.append(dict(epic=q.epic,sign=r['sign'],chosen_k=r['index'],cycle=int(n),**l))
        for i,k in enumerate(q.k):
            grids.append(dict(epic=q.epic,phase=j,index=k,n=g.n[i],z=g.z[i],expected_z=g.mu[i],
                A=g.A[i],B=g.B[i],ln_dip=g.dip.lnr[i],ln_rise=g.rise.lnr[i],
                log_p_weighted_dip=g.dip.lp[i] if g.cov[i]else None,log_p_weighted_rise=g.rise.lp[i]if g.cov[i]else None))
            if j:continue
            for l,n in enumerate(q.cycles):
                u=g.w
                stamps.append(dict(epic=q.epic,index=k,cycle=n,bkjd=g.center[i,l],used=g.good[i,l],observed=u.obs[trial],
                    coverage=u.cover[trial],contacts=u.contacts[trial],gap_reset=u.reset[trial],gap_band=u.opt[trial],a=g.a[i,l],b=g.b[i,l]))
                trial+=1
    return reference,sgn,grids,stamps,phot
def concordance(ref,sign,index):
    totals=[]
    x=[w for w in ref if int(w['index'])==index]
    for c in sorted({int(r['cycle'])for r in x}):
        v=np.array([sign*float(w['z'])for w in x if int(w['cycle'])==c])
        totals.append(dict(cycle=c,n=len(v),n3=int((v>=3.).sum()),nminus3=int((v<=-3.).sum()),
             median=float(np.median(v)),alert=bool(len(v)>=12 and (v>=3.).sum()>=math.ceil(.20*len(v)))))
    return totals
def decide(raw,q,dest):
    e=q.epic
    if raw is None or not raw.meta['usable']:
        return dict(epic=e,verdict='product_or_coverage_failure',original_screen=False,
          inventory=meta(raw)if raw is not None else None,
          rows=[dict(epic=e,sign=u,eligible=False,recovery=False,status='insufficient')for u in (1,-1)])
    s=prep(raw)
    v,sgn,grids,stamps,phot=phases(s,q)
    a,trend,cells=score(s,q,detail=True)
    for k,h in [('phases',sgn),('bins',grids),('windows',stamps),('selected_events',phot),('offsets',trend),('phase_cells',cells)]:
        emit(dest/(k+'.csv.gz'),h)
    refs=[r for r in rows(OUT/'null.csv.gz')if int(r['clock'])==e]
    sync=[r for r in rows(OUT/'synchronous.csv.gz')if int(r['clock'])==e]
    tests=[];extra={}
    for j,((r,events),g)in enumerate(v):
        sg=r['sign'];u=a[j];assert u['sign']==sg
        i=(g.dip if sg==1 else g.rise).i
        cmp=empirical(r,refs);control=concordance(sync,sg,r['index'])
        # Secondary phases have the same conditional period, including the shear.
        dt=(q.period+q.grad*q.dt[i])*.5
        secon,_=local(s,q,g.center[i]+dt,sg)
        opposite=bool(secon['nstrong']>=2 and secon['zcheck']>=3.5 and secon['sff']>1.5)
        coincident=any(d['alert']and events[list(q.cycles).index(d['cycle'])]['used']for d in control)
        r0=dict(epic=e,**r,**{'shuffle_'+k:v for k,v in u.items()if k not in ('sign','shuffle_pass')},shuffle_pass=u['shuffle_pass'],
           **cmp,secondary_z=secon['zcheck'],secondary_sff=secon['sff'],secondary_alert=opposite,field_alert=coincident)
        # Never refit, change phase or substitute a second clock after a failure.
        passed=bool(r['supported'] and u['shuffle_pass']and not opposite and not coincident)
        r0.update(eligible=bool(r['adequate']),recovery=passed,strong30=bool(passed and r['p_30']<=ALPHA and u['stress']<=ALPHA),
             strong478=bool(passed and r['p_all']<=ALPHA and u['all_trials']<=ALPHA),
             status='recovery'if passed else 'insufficient'if not r['adequate']or r['coverage']<.20 else
                 'low_predicted_power_miss'if r['power']<.50 else 'miss')
        tests.append(r0)
        extra[str(sg)]=dict(secondary=secon,field=control)
    dip,rise=tests
    if rise['recovery']:outcome='brightening_alert'
    elif dip['recovery']:outcome='exploratory_recurrence'
    elif dip['supported']:outcome='recurrence_vetoed'
    else:outcome=dip['status']
    return dict(epic=e,verdict=outcome,original_screen=False,inventory=meta(raw),rows=tests,diagnostics=extra)
def encode(v):
    import json
    def default(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x))
    return (json.dumps(v,sort_keys=True,indent=2,allow_nan=False,default=default)+'\n').encode()
def both(raws,dest):
    assert set(raws)==set(TARGET)
    out={};tab=[]
    for e,q in models().items():
        z=decide(raws[e],q,dest/str(e));out[str(e)]=z;tab+=z['rows']
        print(e,z['verdict'],[(a['sign'],a.get('z'),a.get('shuffle_rank'))for a in z['rows']])
    assert len(tab)==4 and all(not r['original_screen'] for r in out.values())
    pin(dest/'decision.json',encode(out));emit(dest/'summary.csv',tab)
    return out
