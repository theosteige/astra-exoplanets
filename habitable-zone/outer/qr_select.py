"""Check exact VizieR filters on authorized date and instrument projections only."""
from qr_window import *
def expression(rows):
    ix=sorted({int(z['recno'])for z in rows})
    if len(ix)!=len(rows)or not ix:raise ValueError('identifiers')
    groups=np.split(ix,np.flatnonzero(np.diff(ix)>1)+1)
    return ','.join(str(g[0])if len(g)==1 else str(g[0])+'..'+str(g[-1])for g in groups)
def subset(r,role):
    return [x for x in read(Q/'parts.csv')if x['id']==r['id']and x['role']==role]
def verify_projection(r,role='discovery'):
    x=subset(r,role)
    spec=expression(x)
    opts={'-source':r['path'],'-out':r['fields'],'-out.max':str(len(x)+1),'recno':spec}
    for j in range(3):
        d,b=get(BASE,opts,45)
        if d.get('status')==429:raise ValueError('rate limited')
        if d.get('status')==200 and b.startswith(b'#'):break
        time.sleep(4.+j*3)
    q=check(dict(r,expected=str(len(x))),b)
    assert len(q)==len(x)
    old={z['recno']:z for z in x}
    for z in q:
        o=old[str(z['recno'])]
        if z['raw_time']!=o['raw_time']or z['instrument']!=o['instrument']:raise ValueError('selector mismatch')
    return dict(d,id=r['id'],role=role,filter=spec,n=len(x))
def run():
    if (Q/'allocation.json').is_file():raise FileExistsError
    receipts=[]
    for r in authorized(CODE):
        if r['id']not in ('q00','q01','q05'):continue
        d=verify_projection(r)
        receipts.append(d)
        print(d['id'],d['n'],d['filter'],flush=True)
        time.sleep(1.4)
    jwrite(Q/'selectors.json',receipts)
if __name__=='__main__':run()
