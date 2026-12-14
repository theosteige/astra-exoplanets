"""Reproduce QR's explicit round(BJD,9) to check the 152 identifier matches. No other fields."""
from qa_power import *
def exact():
    item=allowed(AUTH)['local'];p=ROOT/item['path']
    if not p.resolve().is_relative_to(ROOT.resolve())or p.is_symlink():raise ValueError('source')
    CAL.mkdir(exist_ok=True);note=CAL/'optical.json'
    if note.exists():raise FileExistsError('old date projection')
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    rows=pq.read_table(p,columns=item['columns'],filters=[('object','in',item['object'])],use_threads=False).to_pylist()
    old=sorted(num(r['bjd_proxy'])for r in read('quiet/historical.csv.gz')if r['host']=='Gl 725 A'and r['source']=='neon')
    actual=sorted(num(x['bjd'])for x in rows)
    if len(actual)!=152 or [round(t,9)for t in actual]!=old:raise ValueError('historical overlap')
    f=CAL/'optical.csv';write(f,rows)
    v=dict(seal=AUTH,utc=now(),digest=dig(f),counts=Counter(x['object']for x in rows),source='Same preauthorized object and BJD projection, matching historical QR round(BJD,9) instead of exact floating point.',different=sum(a!=b for a,b in zip(old,actual)),max_days=max(abs(a-b)for a,b in zip(old,actual)),adapter=dig(Path(__file__)))
    jwrite(note,v);print(v)
if __name__=='__main__':exact()
