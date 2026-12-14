"""Lock-ready second timing sample. Exclude all aliases and previously used stars."""
from tx_rank import *
def duplicate(r,objects):
    if r['disp']=='confirmed':return ''
    for q in objects:
        if q['disp']!='confirmed':continue
        p=min(r['period'],q['period']);k=max(r['period'],q['period'])/p
        phase=math.remainder(r['epoch_bjd']-q['epoch_bjd'],p)
        if abs(k-round(k))<.004 and round(k)<=5 and abs(phase)*24.<max(q['hours'],r['hours']):return q['name']
    return ''
def run():
    if (X/'lock.json').exists():raise FileExistsError
    ranked,objects,stars,visits=rank();prim=[];reject=[]
    def useful(q):return q['order']<3 or q['nominal']>=5 or q['snr']>9.
    for q in ranked:
        dup=duplicate(q,objects[q['tic']])
        if dup:reject.append(dict(**q,why='period alias of '+dup));continue
        if not useful(q):reject.append(dict(**q,why='too few exposures away from low-order resonance'));continue
        prim.append(q)
    keep={(r['tic'],r['name'])for r in prim};subjects=sorted({t for t,k in keep},key=int);targets=[];inputs=[]
    for t in subjects:
        for r in objects[t]:
            if duplicate(r,objects[t]):continue
            primary=(t,r['name'])in keep
            targets.append(dict(id='TX%03d'%len(targets),status='explore'if primary else 'context',primary=int(primary),**r))
        inputs.extend(sorted(visits[t],key=lambda v:int(v['sector'])))
    seen={(q['tic'],q['sector'])for q in gzrows(V/'visits.csv.gz')};assert not any((q['tic'],q['sector'])in seen for q in inputs)
    write(X/'objects.csv',targets);write(X/'primary.csv',prim);write(X/'stars.csv',[stars[t]for t in subjects]);write(X/'reject.csv',reject);write(X/'visits.csv.gz',inputs)
    print('selected',len(subjects),len(prim),len(targets),len(inputs),Counter(q['origin']for q in inputs),Counter(v['order']for v in prim),flush=True)
if __name__=='__main__':run()
