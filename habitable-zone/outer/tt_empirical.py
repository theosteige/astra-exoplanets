"""Residual sign-flip stress tests for TOI-1754. Timing shifts, not photometric amplitudes."""
from tt_scan import *
def run():
    rows=[r for r in gzrows(V/'events.csv.gz')if r['id']=='TT088' and int(r['strict'])]
    b=prepare(rows);f,best=spectrum(b);v=best[0]['improve'];draws=65536
    a,d=waves(b,f);rng=np.random.default_rng(19480021);indices=np.unique(b['sec'],return_inverse=True)[1]
    exceed=np.zeros(2,dtype=int);maxima=[]
    for i in range(0,draws,512):
        e=2.*rng.integers(2,size=(len(rows),512),dtype=np.int8)-1.
        sec=2.*rng.integers(2,size=(1+max(indices),512),dtype=np.int8)[indices]-1.
        y=np.column_stack([e,sec])*(b['r']/b['sd'])[:,None]
        result=np.max((a@y)**2+(d@y)**2,axis=0).reshape(2,512)
        exceed+=np.sum(result>=v,axis=1);maxima.append(result)
    samples=np.concatenate(maxima,axis=1)
    out=[]
    for k in range(2):
        pn=(1+int(exceed[k]))/(1+draws)
        out.append(dict(scope=['event','sector'][k],draws=draws,points=len(rows),sectors=len(set(b['sec'])),freqs=len(f),max_gain=v,count=int(exceed[k]),p=pn,bonf_110=min(1.,110*pn),p99=float(np.quantile(samples[k],.99)),max_draw=float(np.max(samples[k]))))
    write(V/'empirical.csv',out);print(out,flush=True)
if __name__=='__main__':run()
