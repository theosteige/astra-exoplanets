"""Use only pre-existing TESS discovery arrays with matching metadata hashes."""
from tt_fit import *
from tt_scan import prepare,spectrum,gain
from scipy.stats import chi2
from tx_rank import X
import tt_fit,tt_scan
def authorize(digest):
    p=X/'lock.json'
    assert sha(p)==digest
    checks=json.loads(p.read_bytes())['files']
    for n,d in checks.items():
        if sha(n)!=d:raise ValueError(n)
    inputs=gzrows(X/'visits.csv.gz');seen=set()
    for r in inputs:
        k=r['tic'],r['sector'];assert k not in seen;seen.add(k)
        assert r['role']=='discovery'and r['cache']and r['method']=='2min'and r['origin']in ['previous','outer']
        assert r['origin']=='outer'or r['was_used']=='True'
        assert not Path(r['cache']).is_absolute()and '..'not in Path(r['cache']).parts
    assert len(seen)==526 and len({t for t,k in seen})==54
    return inputs
def loadone(r):
    a=known(r)
    if a is None:raise FileNotFoundError(r['cache'])
    return dict(tic=r['tic'],sector=r['sector'],n=len(a[0]),array_sha256=array_hash(a),source_sha256=r['archive_sha256']),a
def diagnostic(row,rows):
    if len(rows)<3:return
    b=prepare(rows);s=prepare(rows,'raw');l=prepare(rows,'line')
    z=b['r']/b['sd'];y=s['r']/s['sd'];u=l['r']/l['sd']
    k=np.argmax(abs(z));w=abs(z[k])
    loose=np.mean((z*y>0)&(z*u>0))
    loo=[]
    for i in range(len(rows)):
        well=prepare(rows,mask=np.arange(len(rows))!=i);loo.append(float(well['chi']))
    return dict(id=row['id'],tic=row['tic'],name=row['name'],primary=row['primary'],n=len(rows),span=float(b['span'])*float(row['period']),chi=b['chi'],raw=s['chi'],affine=l['chi'],dof=len(rows)-2,p=chi2.sf(b['chi'],len(rows)-2),p_raw=chi2.sf(s['chi'],len(rows)-2),p_aff=chi2.sf(l['chi'],len(rows)-2),loo=min(loo),worst=w,cycle=rows[k]['cycle'],sector=rows[k]['sec'],align=loose,agree=bool((z[k]*y[k]>0)and(z[k]*u[k]>0)))
def run(code):
    inputs=authorize(code);target=defaultdict(list);vis=defaultdict(list);receipts=[]
    for z in read(X/'objects.csv'):target[z['tic']].append(z)
    for r in inputs:vis[r['tic']].append(r)
    ok=0;fits=[];series=[]
    for t,rows in target.items():
        assert t in vis
        def grab(r):
            m,a=loadone(r);receipts.append(m);return m,a
        tt_fit.read_cache=grab
        summ,arr=tt_fit.process(t,vis,target);fits.extend(summ);series.extend(arr)
        print(t,[(s['id'],s['name'],s['nevents'],round(s['z'],1),s['strict'])for s in summ],flush=True)
    assert len(receipts)==526
    write(X/'all.csv.gz',receipts);write(X/'fits.csv',fits);write(X/'events.csv.gz',series)
    tt_scan.V=X;tt_scan.run()
    timing=[]
    for r in fits:
        z=diagnostic(r,[v for v in series if v['id']==r['id']and v['strict']])
        if z is not None:timing.append(z)
    timing.sort(key=lambda z:z['p']);write(X/'sparse.csv',timing)
    print('recovered',sum(q['recover']for q in fits),'of',len(fits),'n>=3',len(timing),'strict',sum(q['strict']for q in fits),'cadences',sum(r['n']for r in receipts))
if __name__=='__main__':run(sys.argv[1])
