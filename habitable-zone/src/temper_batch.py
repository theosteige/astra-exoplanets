"""Reproducible discovery-only batch handoff. No access to reserved measurements."""
import sys,json
import temper_prior as p
import temper_review as r
import temper_test as t
import temper_id as ident
from pathlib import Path
from hashlib import sha256
def prepare(name,first,last):
    f=p.C/name
    assert not (f/'prospective.json').exists()
    x,plan=p.verify_plan()
    chosen=x.iloc[first:last]
    assert len(chosen)==last-first
    assert all(p.receipt(k).is_file() and (r.WORK/f'{k}.json').is_file() for k in chosen.KIC)
    r.run(first,last,False)
    tab=p.pd.read_csv(r.WORK/f'rank_{first}_{last}.csv')
    assert set(tab.KIC).issubset(set(chosen.KIC))
    previous={k['KIC']for file in p.C.glob('*/prospective.json')for k in json.loads(file.read_bytes())['targets']}
    eligible=p.triage(tab)
    old=eligible.KIC.isin(previous)
    new=eligible[~old].copy()
    info=dict(first=first,stop=last,stars=len(chosen),with_fits=tab.KIC.nunique(),signals=len(tab),
        dips=len(eligible),inverted=len(p.triage(tab,-1)),excluded=sorted(set(eligible.KIC[old])),
        selected=new.KIC.to_list(),batch_module=sha256(Path(__file__).read_bytes()).hexdigest())
    print(info,flush=True)
    if not len(new):return
    f.mkdir(parents=True,exist_ok=True)
    t.write(f/'partition.json',info)
    # Resolve all TICs and detect upstream errors before starting catalog lookups.
    p.a.lookup_kic=ident.safe
    # Try the previous working mirror first.
    def lookup(dst,url):
        result=ident.fetch(dst,url)
        if result and b'RAJ2000'in result and b'DEJ2000'in result:return result
        return ident.mirrors(dst,url)
    p.a.fetch=lookup
    p.metadata(name,new)
    t.fit(name,False)
if __name__=='__main__':prepare(sys.argv[1],*map(int,sys.argv[2:4]))

