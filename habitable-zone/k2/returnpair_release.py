"""Audit and package only an adjudicated family. No archive calls."""
from pathlib import Path
import json,sys
import pandas as pd
from returnpair_clean import evaluate
from returnpair_register import OUT
from returnpair_register import SEAL,PLAN,SOURCES,EPICS,verify,encode,pin,sha
KEY='fe0fb64e7b11af3f54362add346492c11f73bfa96d4837258d1da3b2aef694c2'
def main():
    proof=json.loads((OUT/'authorization.json').read_bytes())
    assert proof['registration_sha256']==KEY and proof['seal']==sha(SEAL.read_bytes())
    verify(KEY)
    receipts=json.loads((OUT/'receipts.json').read_bytes())
    v=json.loads((OUT/'verdict.json').read_bytes())
    assert set(v)==set(receipts)==set(map(str,EPICS))
    table=pd.read_csv(OUT/'summary.csv')
    assert len(table)==4
    for e in EPICS:
        k=str(e);z=v[k];r=receipts[k]
        assert set(r)==set(SOURCES)
        for kind,s in r.items():
            assert s['epic']==e and s.get('campaign',s.get('camp'))==16
            begin=s.get('start',s.get('time'))
            assert begin>=proof['utc']
            assert len(s['sha256'])==64
            if kind=='STATUS':assert s['details']['fields']==['TIME','SAP_QUALITY']
            print(e,kind,begin,s['size'],s['sha256'][:14])
        result=evaluate(z['scores'])
        assert encode(result)==encode(z['decision'])
        g=table[table.epic==e]
        assert g.outcome.eq(result['outcome']).all()and set(g.sign)=={1,-1}
        print(e,result['outcome'])
        print(g[['sign','n','eligible','confirmed_clean','phase_z','family_rank','sff_z','local_z','log_main','log_margin','drop_event','drop_point']].round(4).to_string(index=False))
    if '--seal'in sys.argv:
        assert (OUT/'RESULTS.md').exists()
        paths0={p for p in OUT.rglob('*')if p.is_file()and p.name!='sha256.json'}|{Path('returnpair_release.py'),SEAL,PLAN}
        pin(OUT/'sha256.json',encode({str(p):sha(p.read_bytes())for p in paths0}))
    if (OUT/'sha256.json').exists():
        for p,h in json.loads((OUT/'sha256.json').read_bytes()).items():assert sha(Path(p).read_bytes())==h
        print('Release',sha((OUT/'sha256.json').read_bytes()))
if __name__=='__main__':main()
