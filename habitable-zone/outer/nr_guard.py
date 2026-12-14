"""Disjoint static directions including proper-motion propagation. No velocity tables."""
from sp_guard import programs
from nr_gcns import *
from sp_time import PLAN,roster
def groups():
    for mode,name,data in programs():
        if mode=='block'and name in ('neid','south'):
            names='target_name best_name simbad_id gaia_source_id gaia_dr3_id ra_deg dec_deg exofop_tic'.split()
            data=[{k:x[k]for k in names if k in x}for x in data]
        yield mode,name,data
    yield 'block','SPIRou-current',(r for r in roster()if r['target_name']in PLAN)
    yield 'block','FFI-ridge',src_rows(Path('../ttv/ridge/roster.csv'))
    yield 'block','ridge-guard-explicit',[dict(tic='142944290',target_name='LP888-18')]
def ids(r):
    out={idstring(k)for k in labels(r)}
    for key in ('name','best_name','simbad_id','target_name'):
        if r.get(key):out.add(idstring(r[key]))
    for prefix,choices in [('TIC',('tic','tic2','tid','exofop_tic','TIC','tic_id')),('GAIADR3',('source_id','gaia_source_id','Gaia','gaia_dr3_id'))]:
        for key in choices:
            for tag in str(r.get(key,'')).split():
                if tag.isdigit()and int(tag)>0:out.add(prefix+tag)
    return {v for v in out if len(v)>3}
def track(x,pt):
    ra=math.degrees(math.atan2(pt[1],pt[0]))%360.;de=math.degrees(math.asin(np.clip(pt[2],-1.,1.)))
    a,b=num(x.get('pmra')),num(x.get('pmdec'))
    if not np.isfinite(a+b)or abs(de)>89.99 or (a*a+b*b)<25.:return [pt]
    return [move(ra,de,a,b,y)for y in (2000.,2016.,2027.)]
def run():
    lock();a=read(N/'matched.csv');n=len(a)
    aliases=[ids(x)for x in a];points=np.vstack([np.array([pos(x,yr)for x in a]) for yr in [2000,2016,2022,2027]] + [np.array([sky(x)for x in a])]);hits=[];log=[]
    for mode,name,data in groups():
        src=[];tags=set();digest=hashlib.sha256();nt=0
        for r in data:
            pt=sky(r);codes=ids(r);tags.update(codes);v=[]if pt is None else track(r,pt)
            src.extend(v);nt+=1
            digest.update(json.dumps([sorted(codes),[z.tolist()for z in v]]).encode())
        d=np.full(n,np.inf)
        if src:d=cKDTree(src).query(points)[0].reshape(5,n).min(axis=0)*206265.
        total=0
        for j,x in enumerate(a):
            common=aliases[j]&tags
            if d[j]>400. and not common:continue
            hits.append(dict(target_name=x['target_name'],mode=mode,origin=name,IDs=' '.join(sorted(common)),distance=round(d[j],3)if np.isfinite(d[j])else ''));total+=1
        log.append(dict(origin=name,mode=mode,count=nt,positions=len(src),hits=total,projection=digest.hexdigest()))
    write(N/'projects.csv',log);write(N/'overlap.csv',hits)
    assert {'K2-reseed','K2-return19','K2-tail19','FFI-ridge','south','neid'}<={x['origin']for x in log}
    out=[]
    for x in a:
        names={k:' '.join(z['origin']for z in hits if z['target_name']==x['target_name']and z['mode']==k)for k in ('prior','campaign','block')}
        out.append(dict(**x,**names))
    write(N/'checked.csv',out)
    for x in sorted(out,key=lambda v:-int(v['nights'])):
        if int(x['nights'])>=28 and x['cool']=='1'and not x['block']:print(x['target_name'],x['nights'],x['tic'],x['campaign'][:120],x['prior'][:95],flush=True)
if __name__=='__main__':run()
