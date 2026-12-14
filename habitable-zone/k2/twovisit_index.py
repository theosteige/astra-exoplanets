"""Earlier K2 discovery cohort memberships, based on designs only."""
from pathlib import Path
from collections import Counter
from twovisit_history import R,alloc,allowed,CONTROL,rows,D,sha
from twovisit_headers import keep,blob
import csv,io,sys,gzip
BATCH=('everest','everest2','singlefold','coherent','deep','drift','peer','reseed','precision','imaged','fill','relay','compacts')
def build():
    all0=alloc();m=allowed();ids=set(all0)|set(CONTROL)
    out=[dict(epic=e,role='positive_control'if e in CONTROL else'discovery'if e in m else'excluded')for e in sorted(ids)]
    hashes={}
    for k in BATCH:
        p=D/k/'sample.csv'
        idx={int(a['epic']):a for a in rows(p)}
        hashes[str(p)]=sha(p.read_bytes())
        for s in out:s[k]=s['epic'] in idx
    for s in out:
        if s['role']=='discovery':
            assert s['coherent']and not any(s[k]for k in ('deep','precision','imaged','fill','relay','compacts'))
            assert s['everest']and not s['everest2']
    v=io.StringIO()
    w=csv.DictWriter(v,list(out[0]),lineterminator='\n');w.writeheader();w.writerows(out)
    return v.getvalue().encode(),blob(hashes)
def verify(save=False):
    v,h=build();p=R/'roles.csv';q=R/'prior_memberships.json'
    if save:keep(p,v);keep(q,h)
    assert p.read_bytes()==v and q.read_bytes()==h
    d=[r for r in rows(p)if r['role']=='discovery']
    print('D memberships',{k:sum(r[k]=='True'for r in d)for k in BATCH})
if __name__=='__main__': verify('--save'in sys.argv)
