"""Explore out-of-band aliases, competing periodicities and period-dependent sensitivity."""
from sp_modes import *
def alternative(a,p0,p):
    def basis(period):
        X=project(a,signal(a.t,period));u,d,v=np.linalg.svd(X,full_matrices=False)
        return u[:,d>max(1.e-9,d.max()*1.e-8)]
    c0=basis(p0);c1=basis(p)
    if not c0.shape[1] or not c1.shape[1]:raise ValueError('both quadratures removed by baseline')
    base=np.linalg.norm(c0.T@a.r)**2;alt=np.linalg.norm(c1.T@a.r)**2
    proj=np.linalg.svd(c0.T@c1,compute_uv=False);combined=np.c_[c0,c1]
    fit=combined@np.linalg.lstsq(combined,a.r,rcond=1.e-9)[0]
    gain=fit@fit;h=abs(1./p0-1./p)*np.ptp(a.t)
    return dict(P=p0,alternative=p,resolution=h,correlation=proj.max(),min_corr=proj.min(),rank0=c0.shape[1],rank1=c1.shape[1],primary=base/a.rss,other=alt/a.rss,combined=gain/a.rss,remaining=(gain-alt)/a.rss)
def broad(a):
    n=int(np.ceil(np.ptp(a.t)*(2.15-1./365.)*10.));freq=np.linspace(1./365.,2.15,n+1)
    mag=[];amp=[]
    for u in np.array_split(freq,1+len(freq)//1024):
        q=grid(a,1./u);mag.extend(q.fraction);amp.extend(q.amp)
    values=np.array(mag);ok=np.ones(len(freq),bool)
    for rank in range(1,13):
        if not ok.any():break
        j=np.where(ok,values,-np.inf).argmax();p=1./freq[j]
        ok&=abs(freq-freq[j])>.95/np.ptp(a.t)
        yield dict(star=a.s.star,rank=rank,frequencies=n+1,P=p,K=amp[j],fraction=values[j],in_search=int(period_range(a.s)[0]<=p<=period_range(a.s)[1]))
def compete(s):
    a=build(s);span=np.ptp(s.t);p=gridperiods(s);w=grid(a,p);peaks=split_periods(p,w,s.t,count=3)
    more=list(broad(a));out=[];check=[]
    for rank,k in enumerate(peaks):
        top=p[k];rot=s.params['rot_stress']
        options=[('expanded_'+str(r['rank']),r['P'])for r in more]
        options+=[('rotation_'+str(h),rot/h)for h in (1.,2.,3.,4.)]
        options+=[('sidereal',.9972696),('lunar',29.53059),('year',YR),('halfyear',YR/2.),('day',1.)]
        options+=[('tce_'+r['period'],num(r['period']))for r in read(PUBLIC/'tce_periods.csv')if r['target_name']==s.star]
        options+=[('season_'+str(d),1./abs(1./top+d/YR))for d in (-2,-1,1,2)]
        options+=[('day_'+str(d),1./abs(1./top+d/.9972696))for d in (-2,-1,1,2)]
        for label,per in options:
            row=alternative(a,top,per)
            out.append(dict(star=s.star,rank=rank+1,kind=label,**row))
        phase=(s.t/top)%1.;gap=np.diff(np.r_[np.sort(phase),np.min(phase)+1.]).max()
        H=project(a,signal(s.t,top));sv=np.linalg.svd(H,compute_uv=False)
        check.append(dict(star=s.star,rank=rank+1,P=top,maxgap=gap,infoRatio=sv[-1]/sv[0],sine_sigma=1./sv[-1],inner=s.params['inner'],outer=s.params['outer'],
               nominal_HZ=int(s.params['inner']<=top<=s.params['outer']),alternative_HZ=int(s.params['alt_lo']<=top<=s.params['alt_hi']),
               conservative=int(s.params['green']<=top<=s.params['maximum'])))
    return more,out,check
def run():
    rows,idx=load();sources=aseries(rows,idx);tables=[[],[],[]]
    for name in PLAN[:5]:
        if name not in sources:continue
        for out,values in zip(tables,compete(sources[name])):out.extend(values)
    for output,data in zip(['expanded.csv','alternatives.csv.gz','phase.csv'],tables):write(SP/output,data)
    print([(q['star'],round(q['P'],5),round(q['fraction'],3))for q in tables[0]if q['rank']==1])
if __name__=='__main__':run()
