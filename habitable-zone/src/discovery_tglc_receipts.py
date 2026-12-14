"""Rebuild only previously downloaded early public TGLC discovery products."""
import gzip,json,sys,io
from pathlib import Path
from types import SimpleNamespace
import frontier_discovery as d

def restore(g,meta,vis):
    inputs={r.sec:r for r in vis}
    assert set(inputs)=={l['sector']for l in meta['visits']}
    rows={}
    for v in meta['visits']:
        s=v['sector']
        o=inputs[s]
        assert o.role=='explore' and s<=55 and d.key(g,o)==v['key']
        if 'meta' not in v:continue
        assert v['server'] in ['https://stpubdata.s3.amazonaws.com/mast/hlsp/','https://archive.stsci.edu/hlsps/']
        data=d.get(v['server']+v['key'])
        assert len(data)==v['size'] and d.hb(data)==v['sha']
        t=int(v['meta']['TICID']or 0)
        a,_=d.parse(SimpleNamespace(tic=t,source_id=g),
                    SimpleNamespace(sector=s,camera=o.cam,ccd=o.ccd),'tglc',data)
        rows[str(s)]=a
    assert list(map(int,rows))==meta['good']
    f=io.BytesIO();d.np.savez_compressed(f,**rows)
    assert d.hb(f.getvalue())==meta['npz']
    return f.getvalue()

def main(action,gs):
    assert __debug__
    table,vis,_=d.verify()
    preserve=set(d.pd.read_csv(d.W/'fits/base.csv.gz').source_id)
    preserve.update(x['source_id']for x in json.loads((d.S/'validation/early.json').read_bytes()))
    preserve.update(table[table.control.notna()|table.order.le(820)].source_id)
    binding=d.hashf(d.S/'split.json')
    p=d.S/'training.jsonl.gz'
    if action=='restore':
        assert len(gs)
        todo={int(n)for n in gs}
        data={m['source_id']:m for m in map(json.loads,gzip.decompress(p.read_bytes()).splitlines())}
        assert todo.issubset(data)
        for g in sorted(todo):
            m=data[g];assert m['split']==binding and g not in preserve
            b=restore(g,m,vis[g])
            path=d.path(g)
            path.parent.mkdir(parents=True,exist_ok=True)
            if path.exists():assert path.read_bytes()==b
            else:
                with path.open('xb')as f:f.write(b)
            rec=path.with_suffix('.json')
            if not rec.exists():rec.write_text(json.dumps(m)+'\n')
            d.load(g,vis[g])
            print(g,len(b),m['npz'])
        return
    assert action in ('check','trim')
    out=io.BytesIO()
    paths=[]
    seen=set()
    for r in table.itertuples(index=False):
        g=r.source_id
        if g in preserve:continue
        path=d.path(g)
        m=json.loads(path.with_suffix('.json').read_bytes())
        assert g==m['source_id']and m['split']==binding
        assert set(m['good'])=={v['sector']for v in m['visits']if 'meta'in v}
        if not m['good']:continue
        assert all(o.role=='explore' and o.sec<=55 for o in vis[g])
        assert [d.key(g,o)for o in vis[g]]==[l['key']for l in m['visits']]
        assert all(len(l['sha'])==64 for l in m['visits']if 'meta'in l)
        assert path.is_file()and not path.is_symlink()and d.hashf(path)==m['npz']
        assert g not in seen
        seen.add(g);paths.append((path,m))
        out.write(path.with_suffix('.json').read_bytes())
    print('available',len(paths),sum(q.stat().st_size for q,m in paths),flush=True)
    for j in [0,len(paths)//2,len(paths)-1]:
        path,m=paths[j]
        raw=restore(m['source_id'],m,vis[m['source_id']])
        assert path.read_bytes()==raw
        print('roundtrip',m['source_id'],len(m['good']),len(raw),m['npz'],flush=True)
    b=gzip.compress(out.getvalue(),5,mtime=0)
    print(len(b),d.hb(b),flush=True)
    if not p.exists():
        with p.open('xb')as f:f.write(b)
    assert p.read_bytes()==b and gzip.decompress(p.read_bytes())==out.getvalue()
    if action=='trim':
        assert gs==[d.hb(b)]
        for path,m in paths:
            assert d.hashf(path)==m['npz'] and path==d.path(m['source_id'])
            path.unlink()
        print('evicted',len(paths))
if __name__=='__main__':main(sys.argv[1],sys.argv[2:])
