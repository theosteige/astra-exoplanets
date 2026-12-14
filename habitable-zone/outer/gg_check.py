"""Diagnose the original C2 identity/clock projection by aggregate, returning no new columns."""
from gg_dates import *
CODE='d7598375313296aa79289f061b7f376d4a46fea09188d0cc849cacf8be6fc440'
def run():
    out=U/'c2_issue.json';f=D/'guard_C2.json'
    if out.exists()or json.loads(f.read_bytes())['issue']!='ValueError':raise ValueError('not a clean diagnostic')
    spec,=[v for v in verify(CODE)if v['id']=='guard_C2']
    data,_=local(spec)
    if any(list(x)!=spec['columns']for x in data)or len(data)!=2896:raise ValueError('projection')
    a=np.array([num(x[spec['clock']])for x in data]);good=np.isfinite(a)&(a>48499.5)&(a<61999.5)
    summary=dict(n=len(data),finite=int(np.sum(np.isfinite(a))),valid=int(sum(good)),finite_min=float(np.nanmin(a)),finite_max=float(np.nanmax(a)),affected=dict(Counter(r['target_catname']for r,b in zip(data,good)if not b)))
    print(summary)
    jwrite(out,dict(utc=now(),parent=CODE,failed=dig(f),selector=spec,stats=summary))
if __name__=='__main__':run()
