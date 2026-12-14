"""Aggregate the fixed known-period requirements before interpreting any exploratory signal."""
import sys,json
import pandas as pd
from interlock_catalog import R,F,authorize,CONTROL
from interlock_history import keep,blob
def calibration(t):
    pos=t[t.sign.eq(1)];neg=t[t.sign.eq(-1)]
    assert len(pos)==len(neg)==4 and set(pos.planet)==set(neg.planet)=={'K2-117 b','K2-117 c','K2-332 b','K2-95 b'}
    assert set(t.epic)==CONTROL
    n=lambda a,k:int(a[k].eq(True).sum())if k in a else 0
    count=int(pos.dip_rank.between(1,8).sum())
    p=n(pos,'profile_pass');u=n(pos,'dt_gate')
    mp=n(neg,'profile_pass');mu=n(neg,'dt_gate')
    return dict(top_eight=count,positive_profile=p,positive_integrated=u,mirror_profile=mp,mirror_integrated=mu,
        calibrated=bool(count>=3 and p>=3 and u>=2 and mp==mu==0))
def decide(lock):
    authorize(lock)
    assert json.loads((F/'authorization.json').read_bytes())['registration_sha256']==lock
    science=set(pd.read_csv(R/'sample.csv').epic)
    t=pd.read_csv(F/'controls.csv')
    c=calibration(t)
    r=pd.read_csv(F/'ranks.csv.gz')
    a=pd.read_csv(F/'tests.csv.gz')
    g=pd.read_csv(F/'grid.csv.gz')
    j=pd.read_csv(F/'injections.csv')
    b=pd.read_csv(F/'status.csv')
    assert len(b)==39 and set(b.epic)==science|CONTROL and len(j)==216 and set(j.epic)==science
    assert len(j.drop_duplicates(['epic','sign','radius']))==216 and set(j.sign)=={1,-1} and set(j.radius)=={1.,1.6,2.5}
    key=['epic','sign','rank']
    selected=r[r.selected.eq(True)]
    assert len(a)==len(selected) and not a.duplicated(key).any()
    assert len(a.merge(selected,on=key,validate='one_to_one'))==len(a)
    columns=['epic','sign','rank','period','epoch','duration','finite_pass']
    x=a.loc[a.epic.isin(science),columns].copy()
    x['advance']=x.sign.eq(1)&x.finite_pass.eq(True)&c['calibrated']
    c.update(n_discovery=len(science),retained=int(r.epic.isin(science).sum()),
       phases=int(g.loc[g.epic.isin(science),'phases_or_pairs'].sum()),n_profiled=len(x),
       eligible_dips=int(x.sign.eq(1).sum()),eligible_rises=int(x.sign.eq(-1).sum()),
       pass_dips=int((x.sign.eq(1)&x.finite_pass.eq(True)).sum()),pass_rises=int((x.sign.eq(-1)&x.finite_pass.eq(True)).sum()),
       advance_discovery=int(x.advance.sum()),release='none')
    keep(F/'decision.json',blob(c))
    print(json.dumps(c,indent=2))
if __name__=='__main__':decide(sys.argv[1])
