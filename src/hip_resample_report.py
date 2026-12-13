"""Summarize all saved full period searches. Rerun after the last trials finish.
Reported binomial intervals quantify repeatability for a chosen bootstrap only.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import beta
import json
OUT=Path('results/hip8152')
BS=OUT/'bootstrap'
def limits(hit,n,alpha=.05):
    if n==0:return np.nan,np.nan
    return (beta.ppf(alpha/2.,hit,n-hit+1) if hit else 0.,
            beta.ppf(1.-alpha/2.,hit+1,n-hit) if hit<n else 1.)
def stat(v,r=1):
    n=len(v);h=int(v.sum());lo,hi=limits(h,n)
    return dict(n=n,k=h,frac=h/max(n,1),low=lo,high=hi,hi1=beta.ppf(.95,h+1,n-h) if n>h else 1.)
def recovery(a):
    out=[]
    for method in ['inject','weak']:
        u=a[a.method==method].copy()
        if not len(u):continue
        for k0,k1 in ([(.012,.034)] if method=='inject' else [(.012,.034),(.013,.018),(.018,.023),(.023,.028),(.028,.033)]):
            v=u[u.ki.between(k0,k1)].copy()
            for col in ['nev','nev5','nev12','nsec_inj']:
                for cond,mask in [('all',v.nev>=0),('0',v[col]==0),('1',v[col]==1),('2',v[col]==2),('3',v[col]==3),('4+',v[col]>=4),('3+',v[col]>=3)]:
                    b=v[mask].copy()
                    if not len(b):continue
                    good=b.match1==True
                    other=b[~good]
                    rel=b.d_period/b.pi
                    span=2935.
                    # Distinguish nearest integer and reciprocal aliases roughly.
                    ali=np.minimum(abs(rel-np.round(rel))/rel,abs(1./rel-np.round(1./rel))*rel)*span<.5*b.di
                    out.append(dict(method=method,klo=k0,khi=k1,metric=col,group=cond,**stat(good),
                          any65=int((b.match65==True).sum()),wrong_peak_overlap=int((~good&(b.intersection_over_union>.75)).sum()),
                          ali=int((ali&~good&((rel<.6)|(rel>1.5))).sum()),
                          high_iou=int((b.intersection_over_union>.75).sum()),raw=b.raw_ppm.median(),npts=b.ncad.median(),
                          all_box=b.box_ppm.dropna().median(),ratio=np.nanmedian(b.box_ppm/b.raw_ppm) if b.box_ppm.count() else np.nan,
                          recovered_optim=b[good].d_depth.median()*1.e6,snr=b[good].d_snr.median()))
    return pd.DataFrame(out)
def null(a,act):
    vals=[]
    for method in ['wild','rotate','both']:
        b=a[a.method==method]
        if not len(b):continue
        for sign in ['d','u','either']:
            signs=[sign] if sign!='either' else ['d','u']
            v=np.stack([b[s+'_snr'] for s in signs]).max(0)
            comparable=np.zeros(len(b),bool)
            simsec=np.zeros(len(b),bool)
            for s in signs:
                z=b[s+'_z'].ge(act.d_z)&b[s+'_nosec'].ge(act.d_nosec)
                se=b[s+'_nsec2'].ge(3)&b[s+'_n3'].ge(3)&(b[s+'_chi']<=3.)&(b[s+'_bp']<.5)&(b[s+'_smin']>0)
                comparable|=z&se
                simsec|=z
            row=dict(method=method,sign=sign,observed=act.d_snr,med=np.median(v),q95=np.quantile(v,.95),
                     q99=np.quantile(v,.99),max=v.max(),**stat(v>=act.d_snr),max_seed=b.iloc[np.argmax(v)].seed,
                     both_z=int(simsec.sum()),with_cuts=int(comparable.sum()))
            vals.append(row)
    return pd.DataFrame(vals)
def main(require_complete=False):
    rows=[json.loads(f.read_text()) for f in sorted(BS.glob('*.json'))]
    a=pd.DataFrame(rows)
    assert a[['method','seed']].duplicated().sum()==0
    act=a[a.method=='actual'].iloc[0]
    rein=a[a.method=='readd'].iloc[0]
    np.testing.assert_allclose(act.d_snr,rein.d_snr,atol=1e-6)
    done=True
    for name,seed,n in [('wild',341101,768),('rotate',342101,768),('inject',343101,768),('weak',345101,256)]:
        part=a[a.method==name]
        if sorted(part.seed.to_list())!=list(range(seed,seed+n)):
            done=False
            if require_complete:raise ValueError((name,len(part)))
    a.to_csv(OUT/'resamples.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    h=null(a,act);e=recovery(a)
    h.to_csv(OUT/'resample_null.csv',index=False)
    e.to_csv(OUT/'resample_inject.csv',index=False)
    print('complete',done,'n total',len(a),flush=True)
    print(h[['method','sign','med','q95','q99','max','k','n','hi1','both_z','with_cuts']].round(4).to_string(index=False))
    print(e[(e.method=='inject')&(e.metric=='nev5')][['metric','group','n','k','frac','low','high','any65','high_iou','ratio','snr']].round(3).to_string(index=False))
    return a,h,e
if __name__=='__main__':
    import sys
    main('final' in sys.argv)
