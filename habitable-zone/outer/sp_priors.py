"""Published transit periods and aliases. No photometric series, transit epochs or RV retrieval."""
from sp_claims import *
def run():
    protect();visit={int(i):x['target_name']for x in roster()for i in x['tic'].split()}
    path=H/'data/index/events.parquet'
    records=pq.read_table(path,columns=['tceid','tic','period','period_err','table'],filters=[('tic','in',list(visit))],use_threads=False).to_pylist()
    out=[dict(target_name=visit[int(r['tic'])],**r)for r in records]
    if out:write(PUBLIC/'tce_periods.csv',out)
    print(len(out),[(k,len([x for x in out if x['target_name']==k]))for k in PROPOSE])
    print([(x['target_name'],x['period'])for x in out if x['target_name']not in ('Gl436','Gl699')][:17])
    q=raw(PUBLIC/'tce_claims.json');meta,b=get(q['url'])
    assert q['sha256']==sha(b)
    z=json.loads(b);fields=('tic','period_days','notes')
    jwrite(PUBLIC/'tce_note.json',dict(meta,projection={k:z[k]for k in fields}))
if __name__=='__main__':run()
