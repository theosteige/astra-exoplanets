"""Window functions, conditional residual periodograms, activity indices, phase and other tests.
A periodogram amplitude is not a multiple-search false-alarm probability.
"""
from hip_rv import *
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
def gls(t,x,y,w,f,chunk=3000):
    # Simultaneous fit. Project the sinusoids and the data off the baseline space.
    W=np.sqrt(w/w.sum())
    tx=t-t.mean()
    z=x*W[:,None];res=y*W
    Q=np.linalg.qr(z,mode='reduced')[0]
    R=res-Q@(Q.T@res)
    chi=R@R
    out=[]
    for group in np.array_split(f,len(f)//chunk+1):
        arg=2.*np.pi*group[:,None]*tx
        S=np.sin(arg)*W;C=np.cos(arg)*W
        window=np.hypot(S@W,C@W)**2
        S-=(S@Q)@Q.T;C-=(C@Q)@Q.T
        a=(S*S).sum(1);b=(C*C).sum(1);c=(S*C).sum(1)
        d=S@R;e=C@R
        det=a*b-c*c;det[det<1.e-15]=np.nan;ss=(d*b-e*c)/det;cc=(e*a-d*c)/det
        dc=ss*d+cc*e
        out.append(np.column_stack([group,1./group,window,dc/chi,dc*w.sum(),np.hypot(ss,cc)]))
    return pd.DataFrame(np.vstack(out),columns=['f','p','window','power','delta_chi','K'])
def top_peaks(s,baseline,n=8,what='power'):
    ix=find_peaks(s[what].values)[0]
    order=ix[np.argsort(s[what].values[ix])[::-1]]
    freq=[];rows=[]
    for h in order:
        u=s.iloc[h]
        if all(abs(u.f-g)>.70/baseline for g in freq):
            rows.append(u.to_dict());freq.append(u.f)
            if len(freq)==n:break
    return pd.DataFrame(rows)
def focus(a,base,case,lo=36.,hi=47.):
    f0,_=fit(a,base)
    s=statsrow(a,base+'L',['phase'])
    def f(period,full=False):
        frame={**FR,'L':(period,FR['L'][1])}
        res,l=fit(a,base+'L',('phase',),frame)
        if full:
            i,j=[l['n'].index(k) for k in ['L','phase']]
            cov=l['c'][np.ix_([i,j],[i,j])]
            z=np.array([res['L'],res['phase']]);r=np.linalg.norm(z);kphase=np.array([-z[1],z[0]])/r**2/(2*np.pi)
            dt=np.arctan2(z[1],z[0])/(2*np.pi)
            return dict(p=period,dLL=res['ll']-f0['ll'],k=r,e_k=np.sqrt(z@cov@z)/r,phase_offset=dt,e_phase=np.sqrt(kphase@cov@kphase),sine=z[0],cosine=z[1],e_sine=res['se_L'],e_cos=res['se_phase'])
        return -res['ll']
    dv=FR['L'][0]**2/max(50.,np.ptp(a.t.values))
    grid=np.linspace(lo,hi,101)
    p=grid[np.argmin([f(v) for v in grid])]
    dt=.14
    bb=minimize_scalar(f,bounds=(p-dt,p+dt),method='bounded').x
    d=.004
    sig=np.sqrt(d*d/max(f(bb+d)+f(bb-d)-2*f(bb),1.e-12))
    return [dict(case=case,base=base,mode='fixed',**f(FR['L'][0],True)),dict(case=case,base=base,mode='local',se_p=sig,**f(bb,True))]
def observations(a):
    t=a.t.values;out=[]
    for k,lbl,d in [('L','long',.27),('s','short',.15),('b','b',.16),('c','c',.22)]:
        p,e=FR[k];dt=(t-e+.5*p)%p-.5*p
        out.append(pd.DataFrame(dict(t=t,inst=a.inst,date=a.date,planet=lbl,dist_h=dt*24.,inside=abs(dt)<d*.5)))
    return pd.concat(out,ignore_index=True)
def fitmasks(a):
    o=observations(a);o.to_csv(OUT/'rv_transit_times.csv',index=False)
    tests=[]
    for base in ['bc','bcs']:
        for label in ['long','b','c','short','all']:
            h=o[o.planet==label] if label!='all' else o
            m=a[~a.t.isin(h[h.inside].t)]
            tests.append(statsrow(m,base+'L',case=base+' noRM '+label))
        t=a.t.to_numpy()
        j=2*np.pi*t/365.25
        y=a.copy()
        # Instruments can have seasonal velocity offsets. Test a free yearly sinusoid.
        for n in [1,2,3]:
            z={f'year{k} {name}':trig(j*k) for k in range(1,n+1) for trig,name in [(np.cos,'cos'),(np.sin,'sin')]}
            tests.append(statsrow(y,base+'L',add=z,case=base+' annual '+str(n)))
        for name,where in [('best',a.err<1.65),('pre22',a.t<2600),('early',a.t<2300),('late',a.t>=2300),('recent',a.t>=2470),('V2022',a.season=='V2022')]:
            tests.append(statsrow(a[where],base+'L',case=base+' '+name))
    q=pd.DataFrame(tests)
    q.to_csv(OUT/'rv_robust.csv',index=False)
def run():
    a=data();fitmasks(a)
    peaks=[];focuses=[];special=[];activity=[]
    fp=1./FR['L'][0];freq0=np.array([fp,3*fp,fp/2,fp/3,1./122.,1./365.25,9./365.25,1./26.,1./33.,1./FR['s'][0]])
    tags=['L','L/3','2L','3L','122','year','year/9','26','33','short']
    allscans=[]
    for name in ['all','HIRES','ESPRESSO']:
        v=a if name=='all' else a[a.inst==name]
        t=v.t.to_numpy();span=np.ptp(t)
        fstep=1./(span*14.);fg=np.arange(1./1800.,1./.47,fstep)
        for base in ['bc','bcs','bcL','bcsL']:
            if 'L' not in base:focuses.extend(focus(v,base,name))
            res,det=fit(v,base)
            y=v.y.to_numpy();X=det['x'];w=det['w']
            z=gls(t,X,y,w,fg)
            sub=gls(t,X,y,w,freq0)
            if 'L' not in base:assert abs(sub.delta_chi.iloc[0]-(np.dot(w,det['r']**2)-np.dot(w,fit(v,base,[f'P{FR["L"][0]}'],jit=det['j'])[1]['r']**2)))<1.e-5
            j=top_peaks(z,span,18);j['inst']=name;j['series']=base;peaks.append(j)
            j=top_peaks(z,span,8,'window');j['inst']=name;j['series']='window_'+base;peaks.append(j)
            sub['series']=base;sub['inst']=name;sub['target']=tags;sub['higher']=[(z.power>p).mean() for p in sub.power]
            special.append(sub)
            zz=z[z.f<.4].copy();zz['series']=base;zz['inst']=name;allscans.append(zz)
            if base in ('bc','bcs'):print(name,base,'Pmax,Δχ²',z.loc[z.power.idxmax(),['p','delta_chi']].values.round(3),'L=',np.round(sub.loc[0,['power','delta_chi','K']].astype(float).values,3),flush=True)
        if name=='all':continue
        for col in ['shk','shk20','ha','bis','fwhm']:
            m=v[col].notna().values
            if m.sum()<10:continue
            u=v.loc[m];y=u[col].values;t=u.t.values
            for weighting in ['flat','meas']:
                wtcol='e'+col
                weights=np.ones(len(t))
                if weighting=='meas':
                    if wtcol not in v or (u[wtcol]<=0).any() or not np.isfinite(u[wtcol]).all():continue
                    weights=1./u[wtcol].values**2
                X=np.ones((len(y),1))
                z=gls(t,X,y,weights,fg)
                sub=gls(t,X,y,weights,freq0)
                lab=col+'_'+weighting
                j=top_peaks(z,span,8);j['inst']=name;j['series']=lab;peaks.append(j)
                sub['series']=lab;sub['inst']=name;sub['target']=tags;sub['higher']=[(z.power>p).mean() for p in sub.power]
                special.append(sub)
                zz=z[z.f<.4].copy();zz['series']=lab;zz['inst']=name;allscans.append(zz)
                for base in ['bc','bcs','bcL','bcsL']:
                    _,det=fit(u,base);r=det['r'];pwr=sub.power[0]
                    hrs=stats.spearmanr(r,y)
                    activity.append(dict(inst=name,indicator=col,weights=weighting,base=base,n=len(u),rho=hrs.statistic,p_rho=hrs.pvalue,peak=z.loc[z.power.idxmax(),'p'],fracL=pwr,F_frac=np.mean(z.power>pwr),p_fixed=stats.f.sf(pwr/(1.-pwr)*(len(t)-3)/2.,2,len(t)-3)))
    pd.concat(peaks).to_csv(OUT/'rv_peaks.csv',index=False)
    pd.concat(special).to_csv(OUT/'rv_special.csv',index=False)
    pd.concat(allscans).to_parquet(OUT/'rv_scans.parquet',index=False)
    pd.DataFrame(activity).to_csv(OUT/'rv_activity.csv',index=False)
    q=pd.DataFrame(focuses)
    q.to_csv(OUT/'rv_focus.csv',index=False)
    print(q[['case','base','mode','p','se_p','dLL','k','e_k','phase_offset','e_phase']].round(4).to_string(index=False))
if __name__=='__main__':run()
