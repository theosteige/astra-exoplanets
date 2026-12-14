"""Narrow common-shape discovery fits and signed controls. No alternate source access."""
from gi_fetch import *
from tx_fit import diagnostic
from tt_fit import *
import tt_fit,tt_scan
from pathlib import Path
LOCK='082b408b033329dd745499392b8204b207e726037427a5cda7cb1a5a0d58bf87'
def full():
    ok=verify_gi(LOCK);raw=read(G/'receipts.csv');already=set()
    groups=defaultdict(list);targets=defaultdict(list)
    for z in raw:
        k=z['tic'],z['sector'];assert k in ok and k not in already;already.add(k)
        if int(z['n'])==0:continue
        q=dict(**ok[k],crowd=z['crowd'],expected=z['array_sha256'],source_sha=z['archive_sha256'])
        groups[k[0]].append(q)
    if set(ok)!=already:raise ValueError('missing archive metadata')
    for r in read(G/'clocks.csv'):targets[r['tic']].append(r)
    return groups,targets
def use(q):
    m,a=reload_one(q)
    if m['array_sha256']!=q['expected']or m['archive_sha256']!=q['source_sha']:raise ValueError('changed product')
    return m,a
def tables(out,fit,events):
    out.mkdir(exist_ok=True);write(out/'fits.csv',fit);write(out/'events.csv.gz',events)
    tt_scan.V=out;tt_scan.run();r=[]
    for q in fit:
        w=diagnostic(q,[x for x in events if x['id']==q['id']and x['strict']])
        if w:r.append(w)
    r.sort(key=lambda s:s['p']);write(out/'sparse.csv',r)
    print('summary',sum(q['recover']for q in fit),len(fit),len(r),sum(q['strict']for q in fit),flush=True)
def run():
    vis,targets=full();tt_fit.read_cache=use;fit=[];events=[]
    for t in targets:
        xs,ys=tt_fit.process(t,vis,targets);fit.extend(xs);events.extend(ys)
        for q in xs:print(q['id'],q['name'],round(q['z'],1),round(q['bright'],1),q['strict'],q['nevents'],round(float(q['precision']or 0.),2),flush=True)
    tables(G,fit,events)
if __name__=='__main__':run()
