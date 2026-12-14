"""Exclude the actual FFI and protected footprint in place of two whole-sky geometry-only tables."""
from gx_guard import *
from hx_match import sha as digest
ARCHIVE={'../ffi/cohort.csv','extra-ffi/cohort.csv','extra-ttv/horizons/stars.csv.gz'}
def choose():
    safe();f=Path('../ttv/ffi_footprint.csv')
    if dig(f)!='4958a039d6d58adc156fda71d7fb09f5e648d9881cfa18b68ec7e3c4b0304252':raise ValueError('FFI sample')
    old=read(U/'guard.csv.gz');g=read(U/'gcns.csv.gz');n=len(g)
    if len(g)!=len(old)or any(x['source_id']!=t['source_id']for t,x in zip(g,old)):raise ValueError('row order')
    fields=fieldlist(f,'source_id ra dec pmra pmdec tic'.split());known=set().union(*(labels_only(t)for t in fields))
    points=[]
    for t in fields:
        p=coords(t)
        if p is None:continue
        points.extend(track(t,p))
    tr=cKDTree(points)
    d=np.array([[num(r[k])for k in ['ra16','dec16','pmra','pmdec']]for r in g]);ra,dec,x,y=d.T
    query=np.vstack([vec(ra+(e-2016)*x/3600000./np.cos(np.radians(dec)),dec+(e-2016.)*y/3600000.)for e in YEARS])
    sep=tr.query(query)[0].reshape(len(YEARS),n).min(axis=0)*206265.
    plan=[]
    for t,r,v in zip(g,old,sep):
        if t['in_temp_range']!='True'or t['eligible_ffi2']=='True'or v<=400. or ids(t)&known:continue
        if any(s and s.removesuffix('=id')not in ARCHIVE for s in r['veto'].split('|')):continue
        plan.append(dict(source_id=t['source_id'],ffi_min=round(v,4),former=','.join(sorted(set(z.removesuffix('=id')for z in r['veto'].split('|')if z)))))
    keep={t['source_id']for t in plan};good=[t for t in g if t['source_id']in keep]
    write(U/'assigned.csv.gz',plan)
    jwrite(U/'assigned.json',dict(utc=now(),n=len(plan),rows=len(fields),sha=dig(f),excluded_metadata_only=sorted(ARCHIVE),guards=dig(U/'sources.csv'),assignments=dig(U/'assigned.csv.gz')))
    print('clear metadata only',len(plan),'G<16',sum(num(t['G'])<16 for t in good),'2min',sum(int(t['n_2m'])>0 for t in good),'min',min(r['ffi_min']for r in plan))
def pool():
    if dig(U/'assigned.csv.gz')!=json.loads((U/'assigned.json').read_bytes())['assignments']:raise ValueError('registered metadata')
    labels={q['source_id']for q in read(U/'assigned.csv.gz')}
    return [z for z in read(U/'gcns.csv.gz')if z['source_id']in labels]
if __name__=='__main__':choose()
