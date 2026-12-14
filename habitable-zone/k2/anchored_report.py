"""Report the diagnostic outcomes and matched synthetic controls."""
import json,sys
from pathlib import Path
import pandas as pd
from anchored_catalog import G,O,sha,pin,emit

def run():
    clocks=pd.read_csv(G/'clocks.csv')
    shifts=pd.read_csv(O/'shifts.csv.gz')
    tests=pd.read_csv(O/'fixed.csv')
    candidates=tests[(tests.role=='primary')&(tests.expected==tests.sign)]
    assert len(tests)==56 and len(shifts)==768 and len(candidates)==2
    assert tests.groupby('key').sign.sum().eq(0).all()and set(tests.key)==set(clocks.key)
    controls=tests[(tests.role=='control')&(tests.sign==1)]
    recovery=int(controls.accepted.sum());anti=int(tests[(tests.role=='control')&(tests.sign==-1)].accepted.sum())
    false_control=tests[(tests.role=='other')&(tests.expected==-1)&(tests.sign==tests.expected)]
    out=[];verdict=[]
    for r in candidates.itertuples():
        s=shifts[shifts.key==r.key]
        # The two polarities and three kinds must have the same event coverage.
        assert s.groupby('index').n.nunique().eq(1).all() and s.groupby('index').size().eq(6).all()
        y=s[(s.n>=max(3,r.n-1))&(s.campaigns==2)]
        ok=True
        for sign in (1,-1):
            for k in ('none','transit','impulse'):
                m=y[(y.sign==sign)&(y.kind==k)]
                passed=m.accepted.sum()
                threshold=len(m)>=20 and (passed/len(m)>=.15 if k=='transit'else passed/len(m)<=.05)
                ok &= threshold
                out.append(dict(key=r.key,epic=r.epic,kind=k,sign=sign,all_shifts=64,n=len(m),accepted=passed,
                     as_high=int((m.z>=r.z).sum()),med_z=m.z.median(),med_steady=m.steady.median(),med_wing=m.wing.median(),
                     med_log_dt=m.ln_dt.median(),med_log_flare=m.ln_flare.median(),gate=threshold))
        sufficient=(recovery>=3 and anti==0 and ok)
        consistent=(r.accepted and r.campaigns==2 and r.fcor>=3.5 and r.sff>=2.1 and r.clipped>=3.7)
        verdict.append(dict(key=r.key,epic=r.epic,fixed_pass=r.accepted,consistent=consistent,calibration=sufficient,
                    controls=recovery,wrong=anti,prior_bright=len(false_control),bright_pass=int(false_control.accepted.sum()),
                    review=bool(sufficient and consistent)))
    m=pd.DataFrame(out);v=pd.DataFrame(verdict);emit(O/'calibration.csv',m);emit(O/'verdict.csv',v)
    fs=['key','n','z','no_field','fcor','sff','wing','delete','steady','drop','ln_dt','ln_flare','ln_free','accepted']
    print(tests[tests.expected==tests.sign][fs].round(2).to_string(index=False))
    print(m.round(2).to_string(index=False))
    print(v.to_string(index=False))
    return v

def seal():
    files=[p for p in O.rglob('*')if p.is_file()and p.name!='sha256.json']
    files.extend([G/'registration.json',G/'seal.json'])
    pin(O/'sha256.json',(json.dumps({str(p):sha(p.read_bytes())for p in sorted(files)},indent=2)+'\n').encode())
    print('Result',sha((O/'sha256.json').read_bytes()))

if __name__=='__main__':
    if '--check'in sys.argv:
        for p,h in json.loads((O/'sha256.json').read_bytes()).items():assert sha(Path(p).read_bytes())==h
    run()
    if '--manifest'in sys.argv:seal()
