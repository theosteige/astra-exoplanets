"""Signed rehearsal before opening the reserved TESSCut observations."""
import io,json,sys,time
from pathlib import Path
import numpy as np
import pandas as pd
from far_scenes import HERE,TOP,RPT,FIELDS,fd,read,save,geometry,choices,roster,prev,shape,xp,verify,LOCK
from frontier_pixels import get_controls
from frontier_score import test
from frontier_checks import shifted,plant
from far_search import save as table

def sample(idx):
    return HERE/'samples'/f'{idx}.csv.gz'

def prepare():
    access=geometry()
    assert access==read(HERE/'access.json')
    inst=read(HERE/'instrument.json')
    assert len(inst)==len(access)
    for r in access:xp.response(r,inst[f"{r['tic']}/{r['sector']}"])
    x=choices()
    # Match the final clock list against all completed discovery-only fits,
    # then copy the exact posterior bytes, with all parameter correlations.
    a=shape.summary(True,False).reset_index(drop=True)
    assert list(map(shape.code,a.itertuples()))==list(map(shape.code,x.itertuples()))
    source=[]
    for q in roster().itertuples():
        t=q.tic
        exact=read(FIELDS/f'{t}.json')
        assert str(exact['source_id'])==str(q.source_id)
        assert fd.sha(FIELDS/f'{t}.csv.gz')==exact['sha256']
        for s in sorted(verify()[1][t]):
            h,arr=fd.unpack(LOCK,t,s)
            source.append(dict(tic=t,sector=s,npz=fd.sha(fd.key(t,s)),meta=h))
    keys={(q['tic'],q['sector'])for q in source}
    assert len(keys)==len(source) and not keys.intersection({(q['tic'],q['sector'])for q in access})
    save(HERE/'discovery.json',source)
    times=[]
    for row in x.itertuples(index=False):
        k=shape.code(row)
        path=shape.W/'full'/k/'p.csv.gz'
        dst=sample(row.index_)
        prev.copy_exact(path,dst)
        u=pd.read_csv(dst)
        d=u.to_numpy()
        assert d.shape==(2048,5)
        assert row.sign in (-1,1)and (np.sign(d[:,4])==row.sign).all()
        jobs=[r for r in access if r['tic']==row.tic]
        times.extend(prev.clocks(row,d,jobs))
    clocks=pd.DataFrame(times)
    assert set(clocks.index_)==set(x.index_) and not clocks.duplicated(['index_','cycle']).any()
    table(clocks,HERE/'cycles.csv')
    table(x,HERE/'forecast.csv.gz')
    print('matched early products',len(source),'reserved',len(access),'trials',len(x),'cycles',len(clocks),flush=True)
def signed():
    a=read(HERE/'access.json')
    base=get_controls()
    ctrl=[(r,x)for r,g in base for x in g.values()]
    assert len(ctrl)==7
    rows=[]
    rng=np.random.default_rng(6409985)
    for k,v in enumerate(choices().itertuples(index=False)):
        d=pd.read_csv(sample(v.index_)).to_numpy()
        jobs=[r for r in a if r['tic']==v.tic]
        sets={r['sector']:shifted(ctrl[(k+i)%7],r['midpoint'],rng.uniform(-1.,1.))for i,r in enumerate(jobs)}
        for case in ('expected','individual'):
            i=None if case=='expected'else rng.integers(len(d))
            obs=plant(sets,d,i)
            rows.append(dict(index_=v.index_,tic=v.tic,sign=v.sign,sample=-1 if i is None else i,kind=case,**obs))
    z=pd.DataFrame(rows)
    assert len(z)==52
    table(z,HERE/'injection.csv.gz')
    for case,a in z.groupby('kind'):
        ok=a[a.events>=2]
        print(case,len(ok),ok.expected.median(),ok.gain_pos.median(),ok.gain_neg.median(),(ok.gain_pos-ok.gain_neg).abs().max(),flush=True)
    ok=z[z.kind=='expected'].dropna(subset=['gain_pos'])
    assert len(ok)>=20 and abs(ok.gain_pos-1.).median()<.001 and abs(ok.gain_neg-1.).median()<.001

def bench():
    ctrl=[]
    for r,g in get_controls():
        v=np.array([[r['btjd'],r['period'],r['duration_hours'],.16,r['depth_ppm']]])
        scores,det=test(v,g)
        rev=v.copy();rev[:,4]*=-1.
        # Controlled sign reversal. Offsets change from sign specific to
        # dense only if that branch crosses its predeclared threshold.
        negative,_=test(rev,g)
        np.testing.assert_allclose(scores['prf']['z'],-negative['prf']['z'],atol=1.e-7)
        q=dict(label=r['label'],input=v[0].tolist(),scores=scores,events=det,inverse=negative)
        ctrl.append(q)
        print(r['label'],round(scores['prf']['z_cal'],2),round(negative['prf']['z_cal'],2),flush=True)
    ref=read(prev.HERE/'control_scores.json')
    assert set(q['label']for q in ref)==set(q['label']for q in ctrl)
    for q in ctrl:
        z=next(x for x in ref if x['label']==q['label'])
        assert q['input']==z['inputs']
        for ch in q['scores']:
            for k,y in q['scores'][ch].items():
                if y is None:assert z['scores'][ch][k]is None
                else:np.testing.assert_allclose(y,z['scores'][ch][k],rtol=1.e-9,atol=1.e-10)
    save(HERE/'controls.json',ctrl)
if __name__=='__main__':
    assert __debug__
    for k in sys.argv[1:]:{'prepare':prepare,'injection':signed,'controls':bench}[k]()

