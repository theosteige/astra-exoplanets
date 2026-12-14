"""Static 400 arcsec propagated guard for high-count HIRES candidates. No dates or measurements."""
from hx_match import *
from uv_guard import coverage,track
def all_sources():
    yield from coverage()
    yield 'block','Kepler-resolved',src_rows(Path('../ttv/resolved/metadata.csv'))
    yield 'block','UVES',read(UV/'identities.csv')
    for q in ['../k2/design/extended19/sample.csv','../k2/design/block19/sample.csv','../ttv/resolved/metadata.csv']:
        yield 'block','new-'+Path(q).parent.name,src_rows(Path(q))
def suitable():
    if dig(HXR/'gcns.csv.gz')!=raw(HXR/'coverage.json')['stars']:raise ValueError('stellar data')
    return [q for q in read(HXR/'gcns.csv.gz')if num(q['mass'])<.80 and int(q['n25'])>=15 and num(q['gc_sep'])<=10. and num(q['gc_alt'])>=4.]
def screen():
    check();a=suitable();n=len(a)
    aliases=[ids(z)|{idstring(z[k])for k in ('target_name','simbad','cls_name','harps_name','t19_name')if len(z[k])>=4 and not z[k].isdigit()}for z in a]
    pts=np.vstack([np.array([pos(x,yr)for x in a])for yr in (1997.,2000.,2004.,2008.,2016.,2022.,2027.)])
    hits=[];log=[]
    for role,tag,rr in all_sources():
        h=hashlib.sha256();allx=[];names=set();nt=0
        for row in rr:
            p=sky(row);v=ids(row);u=track(row,p)if p is not None else []
            nt+=1;allx.extend(u);names.update(v);h.update(json.dumps([sorted(v),[g.tolist()for g in u]]).encode())
        sep=cKDTree(allx).query(pts)[0].reshape(7,n).min(axis=0)*206265. if allx else np.full(n,np.inf);matched=0
        for i,x in enumerate(a):
            common=names&aliases[i]
            if not common and sep[i]>400.:continue
            hits.append(dict(id=x['id'],name=x['target_name'],role=role,tag=tag,sep=round(sep[i],4),aliases=' '.join(sorted(common))));matched+=1
        log.append(dict(tag=tag,role=role,records=nt,points=len(allx),matched=matched,projection=h.hexdigest()))
    if not {'K2-extended19','K2-return19','K2-block19','K2-tail19','K2-reseed','south','neid','UVES','NIRPS-current','SPIRou-current','prime-short','Kepler-resolved'}<={x['tag']for x in log}:raise ValueError('coverage')
    write(HXR/'guard_inputs.csv',log);write(HXR/'intersections.csv.gz',hits)
    out=[]
    for z in a:
        relevant=[q for q in hits if q['id']==z['id']]
        blocks={k:' '.join(q['tag']for q in relevant if q['role']==k)for k in ['prior','campaign','block']}
        assigned=bool(blocks['block'])or any(q['tag'].startswith('K2-')or q['tag'].startswith('coord-')or q['tag']in ('co','quiet/tables.csv','cheops/rv/exposures.csv','north/tables.csv')for q in relevant)
        usable=not assigned and num(z['ruwe'])<1.4 and num(z['ipd'])<5 and num(z['u0'])<5. and num(z['gc_alt'])>10.
        extra=max(0,int(z['n25'])-max(int(z['t19_n']),int(z['cls_n'])))
        opt=int(z['n25'])-int(z['cls_n'])
        out.append(dict(**z,**blocks,assigned=int(assigned),usable=int(usable),excess=extra,vscls=opt))
    write(HXR/'guard.csv.gz',out)
    print(n,len(log),len(hits),sum(q['usable']for q in out))
    for r in sorted(out,key=lambda q:-q['excess'])[:22]:
        print(r['target_name'],r['tic'],'U',r['usable'],r['n25'],r['excess'],r['harps_n'],r['prior'][:32],r['block'][:34],r['campaign'][:36])
if __name__=='__main__':screen()
