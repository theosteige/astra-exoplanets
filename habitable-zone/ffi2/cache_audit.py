"""Read-only crosschecks before and after selective cache management."""
from cache_index import protected,sha,OUT,read,F,csv,gzip,byte,utc,json
from cache_inventory.restore import checked
from collections import defaultdict
def audit(after=False):
    reason=protected();ref=read(OUT/'index.json')
    assert ref['sha256']=={'public.csv.gz':'cf12dc05e437722b13324bf6602b0fba6ed144d3eba7e3032da427c5a9edd7bb','train.csv.gz':'03f58177ea4c432eca29fefb7e1d38e8e953ed5f10250b7eb4324474348884e5'}
    assert sha(F/'compact/SHA256SUMS')=='76feaa7497719adf1812cc35996e8b5dff3510a751fe05202185630bab7483a7'
    pub=defaultdict(dict)
    for q in checked('public.csv.gz'):pub[int(q['source_id'])][q['s']]=q
    safe=[];seen=set();protected_digest=0
    assert not(F/'train').is_symlink()
    for row in checked('train.csv.gz'):
        g=int(row['source_id']);sid=str(g)
        p=F/'train'/(sid+'.npz');m=p.with_suffix('.json')
        assert p.as_posix()==row['file']and not p.is_symlink() and not m.is_symlink() and sid not in seen
        seen.add(sid)
        assert sha(m)==row['meta_sha256']
        o=read(m);assert o['extraction_sha256']==row['sha256']and o['source_id']==g
        assert list(o['sectors'])==list(pub[g]) and len(pub[g])==int(row['received'])
        for s,u in o['sectors'].items():
            a=pub[g][s];assert (a['sha256'],a['url'],int(a['bytes']))==(u['sha256'],u['url'],u['size'])
        keep=row['role']=='preserve'
        if keep or not after:
            assert p.is_file() and sha(p)==row['sha256'] and byte(p)==int(row['disk'])
        if keep:protected_digest+=1;continue
        assert row['role']=='past_extraction'and row['reasons']==''and g not in reason and len(pub[g])>0
        if after:assert not p.exists()
        safe.append((p,row['sha256'],int(row['disk'])))
    assert protected_digest==2457 and len(seen)==3680 and len(safe)==1223 and sum(x[2] for x in safe)==659935232
    print('checked',utc(),'protected',protected_digest,'eligible',len(safe),'bytes',sum(x[2] for x in safe),'after=',after,flush=True)
    return safe
if __name__=='__main__':audit()
