"""Confirmed spent-control inputs only. Retain all original misses and signs."""
from interval17_controls import *
from interval17_shuffle import score
from interval17_guard import digest
from interval17_plan import ALPHA
HERE=R/'randomization'
def quality(s,q,x,name,e,case,tests,ph=0.):
    v,trend,detail=score(s,q,ph)
    for r in v:
        a,=[a for a in x if int(a['sign'])==r['sign']]
        tests.append(dict(**name,screened=a['supported']=='True',both=bool(r['shuffle_pass']and a['supported']=='True'),
            **r))
def known(tests):
    # Nearest discovery period among the two candidates is the 17.048 d
    # hypothesis in both instances. Adopt that clock's timing uncertainty.
    src=models()[TARGET[0]]
    for d in rows(C5/'clocks.csv'):
        if d['planet']not in ('K2-332 b','K2-95 b'):continue
        e=int(d['epic']);s=prep(positive(e,5));q=NS(**vars(src))
        q.period=float(d['period']);q.epoch=float(d['epoch']);q.duration=float(d['duration'])
        q.mid=round((2344.-q.epoch)/q.period);q.cycles=q.mid+np.arange(-2,3)
        u=[w for w in rows(OUT/'known.csv')if w['planet']==d['planet']]
        q.depth=float(u[0]['prior_observed_depth']);q.err=.185*q.depth
        quality(s,q,u,dict(analog=e,clock=d['planet'],case='known',polarity=1,phase=0),e,'known',tests)
def run():
    tic=monotonic()
    f=rows(OUT/'null.csv.gz');b=rows(OUT/'injections.csv.gz')
    tests=[];known(tests)
    for i,e in enumerate(sorted(authorized())):
        s=prep(analog(e))
        if s is None:continue
        for q in models().values():
            nu=[r for r in f if int(r['analog'])==e and int(r['clock'])==q.epic]
            for j in OFF:
                a=[r for r in nu if int(r['phase'])==j]
                assert len(a)==2
                if j==0 or any(r['supported']=='True'for r in a):
                    quality(s,q,a,dict(analog=e,clock=q.epic,case='null',polarity=0,phase=j),e,'null',tests,shifted(q,j))
            inject=[r for r in b if int(r['analog'])==e and int(r['clock'])==q.epic]
            for case in VARS:
                for sg in (1,-1):
                    a=[r for r in inject if r['scenario']==case and int(r['polarity'])==sg]
                    assert len(a)==2
                    if not any(r['supported']=='True'for r in a):continue
                    z=a[0]
                    # Recompute original random draw, avoiding serialization loss.
                    seed=int(sha(('frozen timing 17:%d:%d'%(s.epic,q.epic)).encode())[:12],16)
                    rng=np.random.default_rng(seed);delta=rng.normal()*q.sigma;eps=rng.normal()*q.cond
                    assert abs(delta-float(z['delta']))<1.e-10 and abs(eps-float(z['residual']))<1.e-12
                    t=expected(q,[delta])[0]+eps*(q.cycles-q.mid)
                    h=shape(s.t[None,:]-t[:,None],q.duration).sum(axis=0)
                    alt=NS(**vars(q));scale=s.sf/q.sigma_f6 if case!='actual'else 1.
                    alt.depth*=scale;alt.err*=scale;depth=alt.depth*(.70 if case=='matched70'else 1.)
                    assert abs(depth-float(z['input_depth']))<1.e-6
                    u=prep(s,s.f-sg*depth*h,s.s-.89*sg*depth*h)
                    quality(u,alt,a,dict(analog=e,clock=q.epic,case=case,polarity=sg,phase=0),e,case,tests)
        if (i+1)%10==0:print(i+1,round(monotonic()-tic,1),flush=True)
    emit(HERE/'trials.csv.gz',tests);tallies=[];eligible={}
    for e in TARGET:
        ok=True
        for sg in (1,-1):
            vv=[v for v in tests if v['clock']==e and v['sign']==sg]
            for label in VARS:
                a=[x for x in b if int(x['clock'])==e and int(x['polarity'])==int(x['sign'])==sg and x['scenario']==label]
                h=[x for x in a if x['hit']=='True'];correct={int(x['analog'])for x in h}
                keep=[x for x in vv if x['case']==label and x['polarity']==sg and x['both']and x['analog']in correct]
                false=sum(x['case']=='null'and x['both']for x in vv)
                if label=='matched':ok=ok and len(keep)>=1
                tallies.append(dict(clock=e,sign=sg,case=label,n=len(a),local=len(h),and_shuffle=len(keep),
                    false_at_12_offsets=false,stressed_30=sum(x['stress']<=.01 for x in keep),
                    near_05=sum(x['near_p']*4<=.05 for x in keep)))
        eligible[str(e)]=bool(ok)
    emit(HERE/'rates.csv',tallies)
    pin(HERE/'gate.json',blob(dict(eligible=eligible)))
    print('paired transfer',eligible,'elapsed',round(monotonic()-tic,1))
if __name__=='__main__':run()
