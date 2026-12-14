"""Pin the full FFI operational footprint with all roster input digests."""
import csv,gzip,io,json,hashlib,sys
from pathlib import Path

TABLE=Path('design/unused19')
def sha(b):return hashlib.sha256(b).hexdigest()
def parse(b):return list(csv.DictReader(io.StringIO(b.decode())))
def store(p,b):
    if p.exists():assert p.read_bytes()==b
    else:p.write_bytes(b)


def capture(root):
    table=(root/'ttv/ffi_footprint.csv').read_bytes()
    proof=(root/'ttv/ffi_footprint.json').read_bytes()
    doc=json.loads(proof)
    assert sha(table)==doc['sha256']=='4958a039d6d58adc156fda71d7fb09f5e648d9881cfa18b68ec7e3c4b0304252'
    union=set()
    for k,v in doc['inputs'].items():
        b=(root/'ffi'/k).read_bytes()
        assert sha(b)==v
        rows=parse(b)
        if k=='cohort.csv':
            assert len(rows)==57771
            continue
        union.update(r['source_id']for r in rows)
    footprint=parse(table)
    assert len(union)==3680 and len(footprint)==3704
    assert union=={r['source_id']for r in footprint if r['origin']!='neighbor'}
    store(TABLE/'footprint.csv.gz',gzip.compress(table,compresslevel=6,mtime=0))
    store(TABLE/'footprint.json',proof)
    hires=(root/'outer/hires25/priority.csv').read_bytes();audit=(root/'outer/hires25/audit.csv.gz').read_bytes()
    assert sha(hires)=='536c516770606a5af46947505a4d85792982906a52ced3236200bcb4e1e95488'
    assert sha(audit)=='4634f1f86b71d8c546efb61550644bb961395ac17655e05d76e8ba9cca6bb22b'
    row,=[v for v in parse(gzip.decompress(audit)) if v['source']=='k2/design/unused19/sample.csv']
    note=dict(sha256=sha(hires),audit_sha=sha(audit),targets=len(parse(hires)),evidence=row)
    store(TABLE/'hires.json',(json.dumps(note,indent=2)+'\n').encode())


def verify():
    d=json.loads((TABLE/'footprint.json').read_bytes())
    b=gzip.decompress((TABLE/'footprint.csv.gz').read_bytes())
    p=json.loads((TABLE/'provenance.json').read_bytes())['guards']
    assert sha(b)==p['FFIused']['sha256']==d['sha256']
    assert d['inputs']['cohort.csv']==p['FFIinitial']['sha256']
    assert p['FFIused']['n']==3704 and p['FFIinitial']['n']==57771
    h=json.loads((TABLE/'hires.json').read_bytes())
    assert h['targets']==10 and int(h['evidence']['hits'])==0 and float(h['evidence']['closest'])>400.
    f=parse(b)
    assert len(set(r['source_id']for r in f))==3704 and sum(r['origin']=='neighbor'for r in f)==24
    print('Full footprint',len(f),'including 24 neighbors. SHA',sha(b))


if __name__=='__main__':
    if len(sys.argv)>1:capture(Path(sys.argv[1]))
    verify()
