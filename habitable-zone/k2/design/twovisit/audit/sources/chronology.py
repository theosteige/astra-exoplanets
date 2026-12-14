"""Prior survey allocations only. TESS data values and actual timestamps prohibited."""
from pathlib import Path
import csv,gzip,re,sys,json
import pandas as pd,numpy as np
from block19_catalog import emit
from twovisit_headers import keep,blob,sha
P=Path('tmp/twovisit');par=Path('..')
def main(prev):
    u=pd.read_csv(P/'accepted.csv',dtype={'Gaia':str})
    t=u.set_index('tid');ids=set(t.index);sid=set(u.Gaia)
    meta={};roles=[];rec=[]
    def register(p):
        name=('previous/'+str(p.relative_to(prev)))if p.is_relative_to(prev)else str(p.relative_to(par))
        meta[name]=sha(p.read_bytes())
        return p
    def add(tid,sector,k,tag,s):
        assert tid in ids
        roles.append(dict(epic=int(t.loc[tid,'epic']),tid=tid,sector=int(sector),product=k,allocation=tag,source=s,TESS='forbidden'))
    for prefix,k in [('', 'spoc'),('hybrid','ffi')]:
        d=par/'survey'/prefix
        p=register(d/('stars.csv.gz' if prefix else 'stars.csv'))
        f=pd.read_csv(p,dtype={'source_id':str},usecols=['tic','ra16','dec16','source_id','sectors','reserve'])
        sub=f[f.tic.isin(ids)|f.source_id.isin(sid)]
        assert set(sub.tic)=={197245487,46378258}
        for r in sub.itertuples():
            assert t.loc[r.tic,'Gaia']==r.source_id
            assert np.hypot(t.loc[r.tic,'ra16']-r.ra16,t.loc[r.tic,'dec16']-r.dec16)<.5/3600.
            for n in str(r.sectors).split():
                add(r.tic,n,'spoc','reserved' if n in str(r.reserve).split()else'discovery',str(p.relative_to(par)))
        p=register(d/'visits.csv.gz')
        g=pd.read_csv(p,usecols=['tic','sector','reserved'])
        for r in g[g.tic.isin(ids)].itertuples():add(r.tic,r.sector,k,'reserved'if r.reserved else'discovery',str(p.relative_to(par)))
    # No .npz, FITS, public light curves or search value files.
    for p in sorted((par/'survey/receipts').glob('discovery_*.jsonl.gz')):
        register(p)
        with gzip.open(p,'rb')as z:
            for line in z:
                m=re.search(rb'"tic"\s*:\s*(\d+)',line[:85])
                assert m
                if int(m[1])not in ids:continue
                q=json.loads(line);tic=int(q['tic']);typ=q['typ']
                entries=q['m']['records']if typ=='ffi'else q['m']
                for e in entries:
                    assert int(e['TICID'])==tic
                    rec.append(dict(epic=t.loc[tic,'epic'],tid=tic,product=typ,sector=int(e['SECTOR']),
                            summary=str(p.relative_to(par)),sha256=e.get('sha256',''),receipt_utc=e.get('utc','')))
    p=register(par/'ttv/ffi_footprint.csv')
    f=pd.read_csv(p,dtype=str)
    a=f[f.source_id.isin(sid)]
    assert len(a)==1
    s=a.iloc[0];assert s.source_id=='663869010431083520'and s.origin=='training'and s.tic=='178178120'
    p=register(par/'ffi/training_inventory.csv')
    b=pd.read_csv(p,dtype=str);v=b[b.source_id.eq(s.source_id)].iloc[0]
    assert v.meta_sha256==s.sha256 and int(v.n)==3 and int(v.failed)==0
    p=register(par/'ffi/sectors.csv.gz')
    g=pd.read_csv(p,dtype={'source_id':str},usecols=['source_id','sec'])
    full=set(g.loc[g.source_id==s.source_id,'sec'].astype(int))
    assert full=={44,45,46,71,72}
    register(par/'ffi/PLAN.md')
    for n in sorted(full):
        add(178178120,n,'tg','discovery'if n<=55 else'not training','ffi/sectors.csv.gz')
    # Earlier membership metadata, no epochs or observed values.
    p=register(prev/'results/search_cohorts.csv')
    old=pd.read_csv(p,usecols=['tic','batch','n'])
    older=old[old.tic.isin(ids)]
    p=register(prev/'results/nearby.csv')
    near=pd.read_csv(p,usecols=['tic'])
    tic_prior=sorted(map(int,set(near.tic)&ids))
    status=pd.DataFrame(roles)
    earlier=pd.DataFrame(rec)
    k=['tid','sector','product']
    assert status.groupby(k).allocation.nunique().max()==1
    report=status.drop_duplicates(k)
    for r in rec:
        a=report[(report.tid==r['tid'])&(report.sector==r['sector'])&(report['product']==r['product'])]
        assert len(a)==1 and a.iloc[0].allocation=='discovery'
    assert set(report.tid)<={197245487,46378258,178178120}
    print(report.groupby(['tid','product','allocation']).size())
    print(len(rec),'parent receipts. Old cohort',len(older),'prior metadata',tic_prior)
    emit(P/'tess_roles.csv',status);emit(P/'tess_receipts.csv',earlier)
    keep(P/'tess_history.json',blob(dict(originals=meta,older=older.to_dict('records'),nearby=tic_prior,ffi=s.to_dict(),
        training=v.to_dict(),allocation='All TESS, including every reserve, forbidden for every member. The visit label file contains duplicate aliases of allocations, not independent measurements.')))
if __name__=='__main__':main(Path(sys.argv[1]))
