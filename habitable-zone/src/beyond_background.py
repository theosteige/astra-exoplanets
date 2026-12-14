"""Retrospective diagnostics for TIC 233605950. No rescore or new observations.
Reconstruct the exact local affine and quadratic fits for the anomalous visit.
Compare flux to pointing, sky and other PRF amplitudes and show partial slopes.
"""
import numpy as np, pandas as pd, json, sys
import beyond_check as bc
from frontier_score import Event,partial,dev
tic=233605950
def main():
    local=bc.Path('far_work/test/233605950/78.npz')
    r=next(x for x in bc.read('result/receipts.json')if (x['job']['tic'],x['job']['sector'])==(tic,78))
    assert bc.H(local)==r['npz'] and bc.H(bc.DIR/'lock.json')==bc.LOCK
    q=bc.read('lock.json')
    p=bc.DIR/'samples/26.csv.gz'
    assert bc.H(p)==q['inputs'][str(p.relative_to(bc.ROOT))]
    with np.load(local) as ar: data={k:ar[k] for k in ar.files}
    d=pd.read_csv(p).to_numpy()
    e=Event(d[len(d)//512//2::max(1,len(d)//512)],15,data['exp'][0])
    ref_scores=next(row for row in bc.read('result/test.json') if row['index_']==26)['scores']
    rows=[]
    for alt in [False,True]:
        z=list(partial(e,data,np.array([0.]),'prf',alt))
        # The template is held fixed. Estimating a trend for a comparison series
        # is purely a diagnostic. It does not update the locked decision.
        tmp=z[0]
        ref=float(tmp[1][0]/np.sqrt(tmp[2][0]))
        dt=data['t']-e.middle
        k=abs(dt)<=e.half
        x=dt[k];model=np.interp(x,e.grid,e.model,left=0.,right=0.)
        X=np.vander(x,3 if alt else 2)
        Q=np.linalg.qr(X,mode='reduced')[0]
        resid=lambda y:y-Q@(Q.T@y)
        v=resid(model)
        target=resid(data['prf'][k])
        for channel,y0 in data.items():
            if channel in ('t','cadence','index','exp'):continue
            y=y0[k];yc=resid(y)
            fractional=channel in ('prf','static','small','raw_ap')or channel.startswith('neighbor')
            norm=np.median(y)if fractional else 1.
            noise=dev(np.diff(y0)[np.diff(data['t'])<1.55*e.dt])/np.sqrt(2.)
            z0=-float(yc@v)/(np.linalg.norm(v)*noise)
            if channel=='prf':assert abs(z0-ref)<1.e-6
            rows.append(dict(index_=26,tic=tic,sector=78,btjd=e.middle,half_hours=24*e.half,n=len(x),
                  channel=channel,degree=X.shape[1]-1,
                  p05=np.percentile(y,5),p50=np.percentile(y,50),p95=np.percentile(y,95),
                  correlation_with_prf=np.corrcoef(y,data['prf'][k])[0,1],
                  detrended_correlation=np.corrcoef(yc,target)[0,1],
                  units='fraction'if fractional else'original',
                  baseline_resid_rms=np.sqrt(np.mean(yc**2))/norm,
                  projected_dim_fraction=-(yc@v)*.00327996264023/(v@v)*1.e6/norm,
                  raw_projected_z=z0,
                  calibrated_z=z0/ref_scores['quadratic' if alt else channel]['scale'] if
                    channel=='prf' or (not alt and channel in ['small','static']) else np.nan))
    scores=pd.DataFrame(rows)
    a=scores.query("degree==1 and channel=='prf'").calibrated_z.iloc[0]
    old=pd.read_csv(bc.P/'events.csv').query("index_==26 and sector==78").z.iloc[0]
    print("observed",a,old)
    assert np.isclose(a,old,atol=.00001)
    report=scores.to_csv(index=False,float_format='%.12g').encode()
    path=bc.P/'pointing_78.csv'
    if '--save'in sys.argv:
        if path.exists():assert report==path.read_bytes()
        else:path.write_bytes(report)
    elif path.exists():assert path.read_bytes()==report
    print(scores[['degree','channel','correlation_with_prf','detrended_correlation','projected_dim_fraction','calibrated_z']].round(3).to_string(index=False))
    print('half duration (hours)',24*e.half)
if __name__=='__main__':main()

