"""Post-inspection NIRPS quality diagnostics. No extra archive data or detection decisions."""
from nr_metrics import *
from scipy.stats import spearmanr
def quality(v):
    width,contrast,bis=v['act'][1:4]
    return bool(1.<width<=25. and 0.<contrast<=100. and abs(bis)<=5.)
def paired(vals):
    x=defaultdict(list);res=[]
    for z in vals:x[z['night']].append(z)
    for n,rows in x.items():
        if len(rows)<2:continue
        rows.sort(key=lambda q:q['t']);a,b=rows[0],rows[-1]
        sig=np.hypot(a['e'],b['e']);dt=(b['t']-a['t'])*24.;dv=abs(a['y']-b['y'])
        res.append(dict(star=a['star'],night=n,exposures=len(rows),hours=dt,delta=dv,expected=sig,
                  abs_score=dv/sig,both_quality=int(quality(a)and quality(b))))
    return res
def run():
    rows,idx=load();obs,dbg,tab=extract_all(rows,idx);out=defaultdict(list)
    for name in LIST:
        for inst in ('NIRPS','HARPS'):
            r=[v for v in rows if v['star']==name and v['era']==inst and 'data'in v]
            if not r:continue
            rv=np.array([field(q['data'],'ESO QC CCF RV','ESO DRS CCF RVC')for q in r])
            width=np.array([field(q['data'],'ESO QC CCF FWHM','ESO DRS CCF FWHM')for q in r])
            contrast=np.array([field(q['data'],'ESO QC CCF CONTRAST','ESO DRS CCF CONTRAST')for q in r])
            signal_to_noise=np.array([field(q['data'],'SNR')for q in r])
            usable=[z for z in obs if z['star']==name and z['inst']==inst]
            out['quality'].append(dict(star=name,inst=inst,count=len(r),finite=int(np.isfinite(rv).sum()),
                   formal=len(usable),shape=sum(map(quality,usable)),snr=float(np.nanmedian(signal_to_noise)),
                   broad=int(sum(width>25.)),bad_contrast=int(sum((contrast<=0.)|(contrast>100.)))))
            if inst!='NIRPS'or not usable:continue
            out['within']+=paired(usable)
            for flag,chosen in [('formal',usable),('profile',[z for z in usable if quality(z)]),('bright',[z for z in usable if quality(z)and z['act'][-1]>=50.])]:
                s,bad=make(chosen,name)
                if s is None or len(s.t)<9:continue
                try:a=build(s)
                except ValueError:continue
                scatter0=scatter(a.L*a.r);jitter=np.median(a.L)
                controls0=controls(s);v=np.nan;err=np.nan;z0=np.nan
                if controls0:v,err,z0=[controls0[0][k]for k in ('projected','sigma','Z')]
                z3=np.nan;z10=np.nan
                if name in LIST[:3]:
                    p=np.geomspace(s.params['inner'],s.params['outer'],101)
                    mean=np.median([information(a,P)[0]for P in p]);z3=3.*mean;z10=10.*mean
                out['selection'].append(dict(star=name,selection=flag,nights=len(s.t),exposures=len(s.used),err=np.median(s.err),mad=scatter(s.y),fit_sigma=jitter,
                      fit_mad=scatter0,known_projected=v,known_sigma=err,known_z=z0,conditional_z3=z3,conditional_z10=z10))
                for k in ('width','contrast','bis','berv','snr','airmass'):
                    w=s.act[:,PROX.index(k)];m=np.isfinite(w)
                    if sum(m)<9 or np.ptp(w[m])<=0.:continue
                    b=project(a,np.nan_to_num(w,nan=np.nanmedian(w)))
                    out['profile_corr'].append(dict(star=name,selection=flag,key=k,raw=spearmanr(w[m],s.y[m]).statistic,
                        residual=np.corrcoef(b,a.r)[0,1],n=sum(m)))
    for k,v in out.items():
        if v:write(N/(k+'.csv.gz'),v)
    for q in out['selection']:print(q['star'],q['selection'],q['nights'],np.round([q['err'],q['mad'],q['fit_sigma'],q['known_z'],q['conditional_z10']],2))
if __name__=='__main__':run()
