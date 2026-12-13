"""VLT fixed predictions set out in reports/hip8152_discovery.md, before reading the file."""
from pathlib import Path
import numpy as np,pandas as pd
OUT=Path('results/hip8152')
FRAME=np.array([[10.7511248,3973.354682],[19.6050966,3986.17995],[40.75389187,4275.91807],[5.83932,3985.743]])
def design(t):
    return -np.sin(2*np.pi*((t[:,None]-FRAME[None,:,1])/FRAME[None,:,0]))
def wls(v,X,w):
    c=np.linalg.inv(X.T@(X*w[:,None]))
    b=c@X.T@(v*w)
    r=v-X@b
    return b,c,r
def heldout():
    a=pd.read_csv('ref/jy_espresso_dace.csv')
    t=a.bjd.to_numpy()-2457000
    y=a.rv_ms.to_numpy();err=a.rv_err_ms.to_numpy()
    D=design(t)
    assert len(t)==26 and np.isfinite(y+err+t).all()
    a['predbc']=D[:,:2]@np.array([2.631,2.542])
    a['pred40']=D[:,2]*2.295
    a['pred584']=D[:,3]*1.297
    rows=[]
    print(len(t),t.min(),t.max(),np.round(np.quantile(err,[0,.5,1]),2),np.round(y.std(),3))
    for jit in [None,0,1,2.5]:
        w=np.ones(len(y)) if jit is None else 1./(err**2+jit**2)
        for extra in [0,1]:
            b0=a.predbc.to_numpy()+extra*a.pred584.to_numpy()
            y1=y-b0
            y2=y1-a.pred40.to_numpy()
            r1=y1-np.average(y1,weights=w);r2=y2-np.average(y2,weights=w)
            if jit is None and not extra:
                a['res0']=r1;a['res1']=r2
            idx=[0,1,2,3] if extra else [0,1,2]
            X=np.column_stack((np.ones(len(y)),D[:,idx]))
            b,c,r=wls(y,X,w)
            b1,c1,r3=wls(y1,np.column_stack((np.ones(len(y)),D[:,2])),w)
            rows.append(dict(jitter='equal' if jit is None else str(jit),plus_inner=extra,SSR0=w@(r1*r1),SSR1=w@(r2*r2),improvement=w@(r1*r1-r2*r2),RMS0=np.mean(r1**2)**.5,RMS1=np.mean(r2**2)**.5,K40=b1[1],se40=(c1[1,1]*np.dot(w,r3**2)/(len(y)-2))**.5,Kb_free=b[1],Kc_free=b[2],K40_free=b[3],se40_free=(c[3,3]*np.dot(w,r**2)/(len(y)-len(b)))**.5,K584_free=b[-1] if extra else np.nan))
    tab=pd.DataFrame(rows)
    tab.to_csv(OUT/'vlt_heldout.csv',index=False);a.to_csv(OUT/'vlt_predictions.csv',index=False)
    print(tab.round(3).to_string(index=False))
if __name__=='__main__':heldout()
