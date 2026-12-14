"""TESS exclusion history via static manifests and allocation tables only."""
from pathlib import Path
import csv,gzip,re,sys,json
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from block19_catalog import emit
from compacts_headers import keep,blob,sha
P=Path('tmp/spectators');par=Path('..')
def sky(a,b):
    a=np.deg2rad(a);b=np.deg2rad(b)
    return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=-1)
def loc(x):
    ra=x.ra16.to_numpy(float);dec=x.dec16.to_numpy(float)
    vx=x.pmra.fillna(0.).to_numpy(float)/3.6e6/np.cos(np.deg2rad(dec));vy=x.pmdec.fillna(0.).to_numpy(float)/3.6e6
    return np.stack([sky(ra+dt*vx,dec+dt*vy)for dt in (-17.5,-16.,-1.,0.,1.5,6.5,11.,13.)],axis=1)
def main(prev):
    u=pd.read_csv(P/'accepted.csv',dtype={'Gaia':str})
    assert u.tid.is_unique and sha((P/'accepted.csv').read_bytes())=='fb951940d1088a9e45b634fc5016b6ee565da05d5af34b2eda7936a474cb559f'
    t=u.set_index('tid');ids=set(t.index);sid=set(u.Gaia)
    meta={};roles=[];rec=[];prox=[]
    def register(p):
        name=('previous/'+str(p.relative_to(prev)))if p.is_relative_to(prev)else str(p.relative_to(par))
        meta[name]=sha(p.read_bytes());return p
    def add(tid,sector,k,tag,s):
        roles.append(dict(epic=t.loc[tid,'epic'],tid=tid,sector=int(sector),product=k,allocation=tag,source=s,TESS='forbidden'))
    def links(x,name):
        q=loc(u);r=loc(x)
        tree=cKDTree(r.reshape(-1,3))
        dist=tree.query_ball_point(q.reshape(-1,3),2*np.sin(np.deg2rad((401.+u['pad'].max())/7200.)),workers=1)
        n=r.shape[1]
        for i,w in enumerate(u.itertuples()):
            ix={j//n for group in dist[n*i:n*(i+1)]for j in group}
            for j in sorted(ix):
                row=x.iloc[j]
                sep=np.degrees(2.*np.arcsin(.5*np.linalg.norm(q[i][:,None,:]-r[j][None,:,:],axis=-1).min()))*3600.
                if sep>400.+w.pad:continue
                prox.append(dict(epic=w.epic,tid=w.tid,label=name,other_tic=row.tic,gaia=row.source_id,distance=sep,
                    same_tic=str(row.tic)==str(w.tid),same_gaia=row.source_id==w.Gaia,TESS='forbidden'))
    for prefix,k in [('', 'spoc'),('hybrid','ffi')]:
        d=par/'survey'/prefix
        p=register(d/('stars.csv.gz' if prefix else 'stars.csv'))
        f=pd.read_csv(p,dtype={'source_id':str,'sectors':str,'reserve':str},usecols=['tic','ra16','dec16','pmra','pmdec','source_id','sectors','reserve'])
        links(f,'hybrid' if prefix else 'survey')
        sub=f[f.tic.isin(ids)|f.source_id.isin(sid)]
        for r in sub.itertuples():
            assert t.loc[r.tic,'Gaia']==r.source_id
            assert np.hypot(t.loc[r.tic,'ra16']-r.ra16,t.loc[r.tic,'dec16']-r.dec16)<.5/3600.
            for n in str(r.sectors).split():
                add(r.tic,n,'spoc','reserved' if n in str(r.reserve).split()else'discovery',str(p.relative_to(par)))
        p=register(d/'visits.csv.gz')
        g=pd.read_csv(p,usecols=['tic','sector','reserved'])
        for r in g[g.tic.isin(ids)].itertuples():add(r.tic,r.sector,k,'reserved'if r.reserved else'discovery',str(p.relative_to(par)))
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
    f=pd.read_csv(p,dtype={'source_id':str,'tic':str}).rename(columns={'ra':'ra16','dec':'dec16'})
    links(f,'FFIused')
    a=f[f.source_id.isin(sid)|f.tic.isin(set(map(str,ids)))]
    assert a.origin.eq('training').all()
    inv=pd.concat([pd.read_csv(register(par/f'ffi/{k}_inventory.csv'),dtype=str)for k in ('training','supplement','continuation','frontier')],ignore_index=True)
    p=register(par/'ffi/sectors.csv.gz')
    g=pd.read_csv(p,dtype={'source_id':str},usecols=['source_id','sec'])
    register(par/'ffi/PLAN.md')
    for r in a.itertuples():
        s=inv[inv.source_id.eq(r.source_id)]
        assert len(s)==1 and s.iloc[0].meta_sha256==r.sha256 and int(s.iloc[0].failed)==0
        full=set(g.loc[g.source_id==r.source_id,'sec'].astype(int))
        assert sum(n<=55 for n in full)==int(s.iloc[0].n)==int(r.visits)
        for n in sorted(full):
            add(int(r.tic),n,'tg','discovery'if n<=55 else'nontraining','ffi/sectors.csv.gz')
    for n in ['nearby','other_near']:
        p=register(prev/('results/'+n+'.csv'))
        m=pd.read_csv(p,dtype={'source_id':str},usecols=['tic','ra16','dec16','pmra','pmdec','source_id'])
        links(m,'past_'+n)
    p=register(prev/'results/search_cohorts.csv')
    old=pd.read_csv(p,usecols=['tic','batch','n'])
    older=old[old.tic.isin(ids)]
    assert set(older.tic)==set(u[u.prior_tic].tid)
    for row in older.itertuples():
        tic=row.tic
        p=register(prev/f'data/manifests/{tic}.json.gz')
        m=json.loads(gzip.decompress(p.read_bytes()))
        assert m['tic']==tic and len(m['source'])==row.n
        for n,entry in m['source'].items():
            assert int(n)==entry['SECTOR'] and entry['TICID']==tic
            add(tic,n,'old_spoc','discovery','previous/manifest')
            rec.append(dict(epic=t.loc[tic,'epic'],tid=tic,product='old_spoc',sector=int(n),summary='previous/data/manifests/'+p.name,
                     sha256=entry['archive_sha256'],receipt_utc=entry.get('time','')))
    for p in sorted((prev/'results/extra_sectors').glob('*_lock.csv')):
        b=pd.read_csv(register(p),usecols=['tic','sector'])
        assert not b.tic.isin(ids).any()
    status=pd.DataFrame(roles,columns=['epic','tid','sector','product','allocation','source','TESS'])
    receipts=pd.DataFrame(rec,columns=['epic','tid','product','sector','summary','sha256','receipt_utc'])
    linksdf=pd.DataFrame(prox,columns=['epic','tid','label','other_tic','gaia','distance','same_tic','same_gaia','TESS'])
    print('crosslinked',len(linksdf),'nearby',len(linksdf[linksdf.same_tic.eq(False)]))
    key=['tid','sector','product']
    assert status.empty or status.groupby(key).allocation.nunique().max()==1
    distinct=status.drop_duplicates(key)
    for r in rec:
        c=distinct[(distinct.tid==r['tid'])&(distinct.sector==r['sector'])&(distinct['product']==r['product'])]
        assert len(c)==1 and c.iloc[0].allocation=='discovery'
    assert not receipts.duplicated(key).any() and receipts.sha256.str.fullmatch('[a-f0-9]{64}').all()
    print(distinct.groupby(['product','allocation']).size().to_string())
    print('receipt counts',receipts.groupby('product').size().to_dict(),'missing sha',sum(receipts.sha256.eq('')))
    print('roles',len(distinct),'direct',len(set(status.tid)),'prior search',len(older))
    for name,df in [('roles',status),('receipts_full',receipts),('footprint',linksdf)]:
        emit(P/('tess_'+name+'.csv'),df)
    keep(P/'tess_history.json',blob(dict(originals=meta,earlier=older.to_dict('records'),ffi=a.to_dict('records'),
        allocation='All TESS, including every reserve, forbidden for every member. The role file includes duplicated references to the same visits. Nontraining labels in the FFI program are geometry only. No TESS time series, rankings, or event forecasts used.')))
if __name__=='__main__':main(Path(sys.argv[1]))
