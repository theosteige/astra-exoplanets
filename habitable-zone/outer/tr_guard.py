"""All-program 400 arcsec exclusion and identifier ledger. No measurements."""
from tr_match import *
def operations():
    yield from programmes()
    for k in ['../ttv/ffi_footprint.csv','../ttv/gap/proposal.csv','../ttv/ngts/mirror/all_guard.csv','../ttv/ngts/potential.csv','gaiaultra/directions.csv.gz']:
        p=Path(k);fs=[x for x in 'source_id tic tid GaiaDR3 ra dec ra16 dec16 pmra pmdec'.split()if x in columns(p)]
        yield k,fieldlist(p,fs)
    p=Path('../astra-exoplanets/habitable-zone/frontier/stars.csv.gz')
    if dig(p)!='4e10b58e84406f0524991023479d269f690eaf4f3923958c5b33b4355ae61da4':raise ValueError('parent programme changed')
    f=[r for r in fieldlist(p,'source_id ra dec pmra pmdec tier tic'.split())if r['tier']!='check']
    if len(f)!=14718:raise ValueError('frontier mismatch')
    yield 'parent-frontier',f
    yield 'locked-controls',[dict(name='TRAPPIST-1',tic='278892590'),dict(name='LP 888-18',tic='142944290')]
def run():
    tr_safe();pa.set_cpu_count(1);pa.set_io_thread_count(1)
    q=read(R/'stars.csv');n=len(q)
    orders=[[pos(r,y)for r in q]for y in YEARS];xyz=np.vstack(orders)
    codes=[labels_only(x)for x in q]
    out=[];hits=[]
    for bank,a in operations():
        hh=hashlib.sha256();labels=set();pt=[];nt=0
        for r in a:
            c=labels_only(r);p=coords(r);z=track(r,p)if p is not None else []
            labels.update(c);pt.extend(z);nt+=1
            hh.update(json.dumps([sorted(c),[x.tolist()for x in z]]).encode())
        sep=cKDTree(pt).query(xyz)[0].reshape(len(YEARS),n).min(axis=0)*206265. if pt else np.full(n,np.inf)
        count=0
        for i,(f,d)in enumerate(zip(codes,sep)):
            hit=labels&f
            if not hit and d>400.:continue
            hits.append(dict(number=q[i]['number'],name=q[i]['name'],bank=bank,ids=' '.join(sorted(hit)),sep=round(d,4)if np.isfinite(d)else''));count+=1
        out.append(dict(name=bank,records=nt,points=len(pt),n=count,projected=hh.hexdigest()))
        if len(out)%20==0:print(len(out),len(hits),flush=True)
    write(R/'banks.csv',out);write(R/'overlaps.csv',hits)
    print('matched',len(hits),len(out));print([(x['name'],x['n'])for x in out if x['n']])
if __name__=='__main__':run()
