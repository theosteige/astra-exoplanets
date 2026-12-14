"""Reporting diagnostics for the discovery analysis. No new periods or target selection."""
from sp_aliases import *
def reporting():
    rows,idx=load();sources=aseries(rows,idx)
    prop={r['target_name']:r for r in roster()};qc=[];power=[]
    for name,s in sources.items():
        a=build(s);design=baseline(s);A=whiten(a.L,design);y=whiten(a.L,s.y)
        coeff=np.linalg.lstsq(A,y,rcond=None)[0];u=np.linalg.pinv(A.T@A)*a.scale**2
        pm=num(prop[name]['pm']);distance_pc=1000./num(prop[name]['plx'])
        v=4740.4704635*pm*distance_pc
        secular=v*v/(distance_pc*3.085677581491367e16)*(365.25*86400.)
        qc.append(dict(star=name,n=len(s.t),baseline=np.ptp(s.t),trend_yr=coeff[1]*365.25/np.ptp(s.t),e_trend=np.sqrt(u[1,1])*365.25/np.ptp(s.t),perspective_yr=secular,jitter=a.jitter,mad=scatter(s.y),
                       model_scatter=scatter(a.r*a.L),white_median=np.median(s.err),fitted_median=np.median(a.L),multi=int(sum(s.nexp>1))))
        if name not in PLAN[:5]:continue
        points=np.geomspace(*period_range(s),101)
        values=[]
        for p in points:
            X=project(a,signal(a.t,p));v=np.linalg.svd(X,compute_uv=False)
            sensitivity=K(1.,p,s.params['mass'])*np.linalg.norm(v)/np.sqrt(2.)
            values.append((p,sensitivity,K(1.,p,s.params['mass'])*min(v)))
        x=np.asarray(values);med=np.median(x[:,1]);low=np.median(x[:,2])
        inj=[v for v in read(SP/'injections.csv.gz')if v['star']==name]
        for m in [3.,10.]:
            test=[q for q in inj if num(q['mass'])==m];assert len(test)==36
            z=[v for v in test if int(v['within_half_resolution'])]
            power.append(dict(star=name,mass=m,conditional_meanphase=med*m,conditional_worstphase=low*m,median_sigma=np.median(a.L),templates=len(test),return_half=len(z),positive=sum(num(v['orientation'])>0 for v in z),inverted=sum(num(v['orientation'])<0 for v in z),
                     recovered_above5=sum(num(v['Z'])>=5. for v in z)))
    write(SP/'precision.csv',qc);write(SP/'recovery.csv',power)
    for r in power:print(r['star'],r['mass'],round(r['conditional_meanphase'],2),r['return_half'],r['recovered_above5'])
if __name__=='__main__':reporting()
