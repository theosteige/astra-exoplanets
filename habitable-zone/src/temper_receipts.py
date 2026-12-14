"""Offline survey ledger. Restore discovery records, never any reserved photometry."""
from pathlib import Path
import io, json, gzip, hashlib, sys, zipfile, re
import temper_discovery as d
import temper_review as r
import temper_prior as p
import temper_stream as stream

HERE=d.C/'discovery'
def digest(b):return hashlib.sha256(b).hexdigest()
def put(path,b):
    if path.exists():
        assert path.read_bytes()==b,path
    else:d.save(path,b)
def label(a,b):return HERE/f'rows_{a:05}_{b:05}.zip'
def members(i):
    return [f'temper_results/{i}.json.gz',f'temper_review/{i}.json']
def audit(row,main,local,lock,utc):
    q=list(map(int,row.train.split()))
    t=set(map(int,row.test.split()))
    assert not t.intersection(q)
    assert b'/Users/' not in local
    raw=gzip.decompress(main);assert b'/Users/' not in raw
    assert not re.search(rb'github_pat_|gh[pousr]_[a-zA-Z0-9]{10}',raw)
    obj=json.loads(raw)
    assert obj['KIC']==row.KIC and obj['lock']==lock and obj['train']==q
    assert sorted(q)==sorted([i['QUARTER']for i in obj['records']]+obj['missing'])
    assert len(obj['extracted'])==(3 if obj['records']else 0)
    for m in obj['records']:
        assert m['utc']>utc and m['KEPLERID']==row.KIC and m['QUARTER'] not in t
        assert len(m['sha256'])==64 and m['bytes']>0 and m['bytes']%2880==0
    reviews=json.loads(local)
    assert all(i['KIC']==row.KIC and i['receipt_sha']==digest(main)for i in reviews)
    return [len(obj['records']),len(obj['missing']),sum(i['bytes'] for i in obj['records']),
            len(obj['scans']),len(reviews),int(bool(reviews))]
def putzip(z,name,data):
    member=zipfile.ZipInfo(name,(1980,1,1,0,0,0))
    member.create_system=3;member.external_attr=0o100644<<16
    z.writestr(member,data,compress_type=zipfile.ZIP_STORED if name.endswith('.gz')else zipfile.ZIP_DEFLATED,
               compresslevel=None if name.endswith('.gz')else 6)
def one(x,v,a,b,op):
    sub=x.iloc[a:b]
    assert 0<=a<b<=len(x)and b-a<=500
    out=label(a,b);idx=out.with_suffix('.json')
    lock=d.hashf(d.C/'allocation.json')
    if op=='pack' and not out.exists():
        data=io.BytesIO()
        with zipfile.ZipFile(data,'w')as z:
            for row in sub.itertuples(index=False):
                names=members(row.KIC); pair=[Path(f).read_bytes()for f in names]
                audit(row,*pair,lock,v['utc'])
                for k,m in zip(names,pair):putzip(z,k,m)
        put(out,data.getvalue())
    scores=[]
    with zipfile.ZipFile(out)as z:
        assert [m for i in sub.KIC for m in members(i)]==z.namelist()
        for row in sub.itertuples(index=False):
            names=members(row.KIC);pair=list(map(z.read,names))
            scores.append(audit(row,*pair,lock,v['utc']))
    total=[int(n)for n in d.np.sum(scores,axis=0)]
    keys=['retrieved','absent','bytes_read','scans','reviews','stars_reviewed']
    report=dict(first=a,stop=b,allocation_sha256=lock,sha256=d.hashf(out),count=len(sub),**dict(zip(keys,total)))
    assert report['retrieved']+report['absent']==int(sub.nq.sum()-sum(len(c.split()) for c in sub.test))
    if op=='pack' and not idx.exists():put(idx,(json.dumps(report,indent=2)+'\n').encode())
    assert json.loads(idx.read_bytes())==report
    if op=='restore':
        with zipfile.ZipFile(out)as z:
            for name in z.namelist():put(Path(name),z.read(name))
    print(a,b,total,report['sha256'][:14],flush=True)
    return total
def reproduce(ids):
    x,plan,cal=stream.context()
    for k in ids:
        [row]=x[x.KIC==k].itertuples(index=False)
        rec=d.read(k);data=d.recover(row,plan,False)
        assert rec['scans']==d.tabulate(row,data),k
        local=stream.from_memory(row,rec,data,cal,plan)
        assert local==(r.WORK/f'{k}.json').read_bytes()
        print('Discovery and local checks reproduced',k,len(rec['records']),len(json.loads(local)))
def locked_ids():
    return {m['KIC'] for file in d.C.glob('*/prospective.json')for m in json.loads(file.read_bytes())['targets']}
def trim(x,v,a,b,execute=False):
    """Only verified low-ranked, non-control, non-promoted discovery caches."""
    for i in range(a,b,500):one(x,v,i,min(i+500,b),'verify')
    protected=locked_ids()
    for file in d.C.glob('*/selection.csv'):protected.update(d.pd.read_csv(file).KIC)
    for file in r.WORK.glob('rank_*.csv'):
        df=d.pd.read_csv(file)
        for sign in [-1,1]:protected.update(p.triage(df,sign).KIC)
    rows=[]
    for row in x.iloc[a:b].itertuples(index=False):
        k=row.KIC;dest=d.cached(k)
        if row.control or k in protected or not dest.is_file():continue
        if dest.is_symlink():raise ValueError(dest)
        d.recover(row,v,False)
        rows.append(dict(kic=int(k),size=dest.stat().st_size,digest=d.hashf(dest),receipt=d.hashf(d.receipt(k))))
    if execute and rows:
        tab=d.pd.DataFrame(rows)
        put(HERE/f'optional_{a:05}_{b:05}.csv',tab.to_csv(index=False).encode())
        for item in rows:
            cache=d.cached(item['kic']);assert d.hashf(cache)==item['digest'];cache.unlink()
    print('trim'if execute else 'preview',len(rows),sum(i['size']for i in rows),len(protected))
if __name__=='__main__':
    op=sys.argv[1]
    if op=='reproduce':reproduce(list(map(int,sys.argv[2:])))
    else:
        x,v=d.verify_plan();a,b=map(int,sys.argv[2:4])
        if op in ['trim','preview']:trim(x,v,a,b,op=='trim')
        else:
            assert op in ['pack','verify','restore']
            result=d.np.sum([one(x,v,i,min(b,i+500),op)for i in range(a,b,500)],axis=0)
            print('Total recoveries, gaps, raw bytes, scans, local rows, contributing stars',result.tolist())

