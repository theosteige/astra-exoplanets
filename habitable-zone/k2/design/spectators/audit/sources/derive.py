"""Materialize small deltas from signed, earlier disjoint Interlock code without editing it."""
import hashlib,json,sys
from pathlib import Path
D=Path('design/interlock')
R=Path('design/spectators')
def src(k):
    p=Path('interlock_'+k+'.py')
    assert hashlib.sha256(p.read_bytes()).hexdigest()==json.loads((D/'registration.json').read_bytes())['inputs'][str(p)]
    t=p.read_text()
    for name in ('catalog','history','earlier','run','status','headers','static','restore','decide'):
        t=t.replace('interlock_'+name,'spectators_'+name)
    return t
def save(label,t):
    p=Path('spectators_'+label+'.py')
    compile(t,str(p),'exec')
    p.write_text(t)
def static():
    v=src('static')
    k=v.index('    for name in')
    j=v.index('    for p in',k)
    v=v[:k]+'''    for x in 'census guard filter_roles chronology catalogs setup derive'.split():
        keep(C/(x+'.py'),(B/(x+'.py')).read_bytes())
    keep(C/'allocate.py',Path('design/interlock/audit/sources/allocate.py').read_bytes())
    keep(V/'PROPOSAL.md',(B/'PROPOSAL.md').read_bytes())
    for k in 'member guard guarded strata accepted prospective components all_pairs late directions files positions tess_roles tess_footprint tess_receipts_full'.split():
        p=B/(k+'.csv')
        keep(V/(k+'.csv.gz'),gzip.compress(p.read_bytes(),mtime=0))
    for k in 'inputs tess_history catalog_plan'.split():
        keep(V/(k+'.json'),(B/(k+'.json')).read_bytes())
    p=Path('../ttv/cascade/pairs.csv')
    assert sha(p.read_bytes())=='f34fcf5071455c6748950f56a723092e06b62f08f3ee47844ff14223b1bfc978'
    emit(V/'cascade.csv',pd.read_csv(p,usecols=['KIC','ra','dec']))
'''+v[j:]
    k=v.index("    for k in 'synthetic")
    j=v.index("def load",k)
    v=v[:k]+v[j:]
    v=v.replace("len(g)==131","len(g)==135").replace("==151 and len(m)==86","==54 and len(m)==37").replace("sum()==56","sum()==7").replace('m.prior_tic.sum()==3','m.prior_tic.sum()==0')
    k=v.index("    assert status.TESS")
    j=v.index("    assert not set(load('late')",k)
    v=v[:k]+'''    assert status.empty and receipts.empty
    assert m.train.isin(['5','6']).all()and m.test.isin(['17','18']).all()
    cascade=pd.read_csv(V/'cascade.csv')
    assert len(cascade)==35 and cascade.dec.min()-x.dec.max()>.5
    assert not set(x.epic)&set(pd.read_csv('design/interlock/audit/member.csv.gz',dtype=COLS).epic)
    assert not set(x.epic)&set(pd.read_csv('design/repeat079/passages.csv',dtype=COLS).epic)
'''+v[j:]
    v=v.replace('len(check_prior())==154','len(check_prior())==55')
    v=v.replace("        assert not gaps or min(gaps)>=150.",'''        pairs=[graph.sep(pos[b],pos[j])for j in subset if j!=b]
        assert min(gaps)<150. and min(pairs)>=150.
        assert np.isclose(min(pairs),u.dtarget) and np.isclose(min(gaps),u.dgroup)
        assert len(subset)>=3 and u.test==('18' if u.train=='5' else '17')''')
    v=v.replace("review('interlock',V)","review('spectators',V)")
    v=v.replace("minimum_pixels=float(pairs.exterior_pixels.min())","minimum_primary_pixels=float(pairs[pairs.primary].exterior_pixels.min()),minimum_spectator_pixels=float(pairs[~pairs.primary].exterior_pixels.min()),close_spectator_pairs=int((~pairs.primary&~pairs.separate).sum())")
    v=v.replace("""    assert not set(map(int,m.epic))""","""    assert len(h)==21 and len(pairs)==100 and not miss
    assert info['minimum_primary_pixels']>=12 and info['close_spectator_pairs']>0
    assert not set(map(int,m.epic))""")
    v=v.replace("'min pixel gap',pairs.exterior_pixels.min()","'min primary gap',info['minimum_primary_pixels'],'close spectators',info['close_spectator_pairs']")
    save('static',v)
if __name__=='__main__':static()
