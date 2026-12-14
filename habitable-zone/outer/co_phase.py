"""Check conjunction phases from 18 illustrative TT088 planar solutions.
Only hypothetical transiting geometries. No limit is inferred for a missed event.
"""
from co_series import *
import tx_pair
def paths(r,steps):
    n=67;a=np.empty(2*n+1);b=np.full(2*n+1,np.nan);d=np.empty(2)
    m=332946.*.582584
    z=tx_pair.library()(float(r['inner'])/m,float(r['mass'])/m,*[float(r[k])for k in ['R','ex1','ey1','ex2','ey2','lambda2']],n,steps,a,b,d)
    if z:raise ValueError(z)
    t0=2662.802223+float(r['shift_at0'])/1440.
    x=np.isfinite(b);times=t0+float(r['p1'])*b[x]
    return times
def run():
    raw=source();pieces=corrected(raw);out=[]
    for r in read(V/'examples.csv'):
        t0=paths(r,128);t1=paths(r,240);assert len(t0)==len(t1)
        err=max(abs(t1-t0))*86400.
        n=np.arange(len(t1));p,ep=np.polyfit(n,t1,1)
        rms=np.std(t1-ep-n*p)*1440.
        for w in [144.,228.,318.]:
            rec=dict(index=r['index'],mass=r['mass'],p2=r['p2'],mean_period=p,j=r['j'],side=r['s'],width=w,outer_rms_min=rms,outer_numerical_sec=err)
            for field in ['y','s']:
                rows=[]
                for b in pieces:
                    t=t1[(t1>b.t[0])&(t1<b.t[-1])]
                    if not len(t):continue
                    mat,_=project_grid(b,np.r_[t,np.arange(b.t[0],b.t[-1],BIN/MIN)],w,field)
                    rows.extend([v for v in mat[:len(t)]if v[1]>0.])
                assert rows
                u,v=np.array(rows).T;rec.update({field+'_depth':u.sum()/v.sum(),field+'_err':1./np.sqrt(v.sum()),field+'_z':u.sum()/np.sqrt(v.sum()),field+'_n':len(v)})
            out.append(rec)
    write(O/'conjunctions.csv',out)
    print('range',min(q['y_z']for q in out),max(q['y_z']for q in out),'largest integration error s',max(q['outer_numerical_sec']for q in out))
    for q in sorted(out,key=lambda z:-abs(z['y_z']))[:4]:print(q['index'],q['width'],round(q['y_z'],2),round(q['s_z'],2),round(q['outer_rms_min'],2),q['y_n'])
if __name__=='__main__':run()
