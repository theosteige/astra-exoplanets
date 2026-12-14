"""Transfer earlier D hashes without permitting mixed or excluded quarters from any combined cache."""
def project(source, d, h):
 d=set(map(int,d));h=set(map(int,h));previous=set(source['train']);reserved=set(source['test'])
 covered={m['QUARTER']for m in source['records']}
 assert d and d<=covered<=previous and h<=reserved and not previous&reserved
 assert covered|set(source['missing'])==previous and not d.intersection(source['missing'])
 drop=previous-d
 retained=[m for m in source['records']if m['QUARTER']in d]
 assert len(retained)==len(d)
 # Removing any formerly available exposure invalidates the entire parent cache. Its
 # hash is retained only for provenance. Restoration is from the individually
 # authenticated public DR25 quarter files in D.
 partial=bool(drop)
 r={k:v for k,v in source.items()if k not in ('records','train','missing','test')}
 r.update(records=retained,train=sorted(d),missing=[],test=sorted(h),partial=partial,
          prohibited_D=sorted(drop),prohibited_H=sorted(reserved-h))
 if partial:
  for name in ['npz','bytes','extracted']:
   if name in r:r['unavailable_'+name]=r.pop(name)
 return r
