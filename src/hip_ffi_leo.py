"""Separate LEO-Vetter rerun on four FFI visits, no engineering-sector data.
Equal 600 s samples. Prefer duration-dependent noise over a local significance.
Only normalization and binning here. The LEO package thresholds are unchanged.
"""
from hip_ffi_pld import *
import hip_leo as leo
from scipy.ndimage import uniform_filter1d
import io,contextlib
L=D/'leo';L.mkdir(exist_ok=True)
def getdata(sec,mode,k='pld25',veto='none'):
    a=pd.read_parquet(D/f'ffi_{sec}_{mode}.parquet')
    # Restore original frame indices so time gaps do not close during filtering.
    ar=load(sec);t=times(sec,ar)
    idx=a.frame.to_numpy()
    n=len(t)
    good=np.zeros(n,bool);good[idx]=a.good.to_numpy()
    if veto.startswith('sky'):
        good[idx[a.sky>float(veto[3:])]]=False
    if veto=='both':good[idx[a.sky>500.]]=False
    if veto in ['both','motion']:
        mask=a.motion_distance>np.quantile(a.motion_distance[a.train],.995)
        good[idx[mask]]=False
    if veto=='two':
        from hip_phot import native
        q=native(sec)
        ii=np.flatnonzero(np.isfinite(q['TIME']))
        j=np.clip(np.searchsorted(q['TIME'][ii],a.t),1,len(ii)-1)
        near=np.where(abs(q['TIME'][ii[j-1]]-a.t)<abs(q['TIME'][ii[j]]-a.t),j-1,j)
        good[idx[q['QUALITY'][ii[near]]!=0]]=False
    f=np.full(n,np.nan);f[idx]=a[k].to_numpy()
    raw=np.full(n,np.nan);raw[idx]=a['raw25'].to_numpy()
    return t,f,raw,good,a
def smooth(t,f,good,omit,length=1.15):
    base0=np.median(f[good&~omit])
    x=np.where(good,f/base0-1.,0.)
    n=int(round(length*.55/np.nanmedian(np.diff(t))))|1
    filt=lambda a:uniform_filter1d(uniform_filter1d(a,n,mode='constant'),n,mode='constant')
    valid=good&~omit
    w=valid.astype(float)
    for i in range(5):
        den=filt(w)
        base=filt(w*x)/np.maximum(den,1.e-9)
        resid=x-base
        sig=robust(resid[valid&(den>.28)])
        a=np.minimum(1.,abs(resid)/(sig*4.75))
        w=valid*(1.-a*a)**2
    ok=good&(den>.12)
    support=(den>.23)&np.isfinite(base)
    new=np.interp(t,t[support],base[support])
    y=(x-new)/(1.+new)
    # Exclude only gross 2% events, with a separate detector-driven veto variant.
    return y,ok&(abs(y)<.02),sig
def sector(sec,mode,key,veto,variant,body='outer'):
    t,f,raw,good,a=getdata(sec,mode,key,veto)
    other=np.zeros(len(t),bool)
    for label,(p,e,k,b,h)in BODIES.items():
        if label==body:continue
        other|=abs(phase(t,p,e))<.81*h/24.
    p,e,k,b,h=BODIES[body]
    x=phase(t,p,e)
    omit=other.copy()
    if variant!='open':omit|=abs(x)<.81*h/24.
    y,ok,sig=smooth(t,f,good,omit,length=2. if variant=='wide' else 1.15)
    ok&=~other
    if variant in ['local','quad']:
        m=ok&(abs(x)<.62)
        ids=np.flatnonzero(m)
        if len(ids):
            split=np.r_[0,np.cumsum(np.diff(t[ids])>.20)]
            for j in np.unique(split[abs(x[ids])<h/48.]):
                ind=ids[split==j]
                bsp=abs(x[ind])>h/40.
                if bsp.sum()<10:continue
                X=np.vander(x[ind],3 if variant=='quad' else 2)
                co=np.linalg.lstsq(X[bsp],f[ind[bsp]],rcond=None)[0]
                local=(f[ind]/(X@co)-1.)
                taper=np.clip((.62-abs(x[ind]))/.11,0.,1.)
                y[ind]=y[ind]+taper*(local-y[ind])
    i=np.flatnonzero(ok)
    n=int(round(600./a.exp.iloc[0]))
    ix=i//n
    counts=np.bincount(ix);keep=counts>=max(1,n-1);cnt=counts[keep]
    def avg(v):return np.bincount(ix,weights=v[i])[keep]/cnt
    nt=avg(t);ry=avg(raw)/np.median(raw[ok])
    z=avg(y)
    ym=(1.+z)/(1.+np.median(z))
    valid=abs(phase(nt,p,e))>h/24
    s0=max(robust(z[valid]),sig/sqrt(n))
    err=s0*np.sqrt(n/cnt)
    return np.column_stack([nt,ry,ym,err,np.full(len(nt),sec)])
def test(mode='plane',key='pld25',veto='none',variant='mask',body='outer'):
    lab='_'.join([mode,key,veto,variant,body])
    file=L/(lab+'.csv')
    if file.exists():return
    a=np.vstack([sector(sec,mode,key,veto,variant,body) for sec in [30,97,107,108]])
    assert np.isfinite(a).all() and np.min(np.diff(a[:,0]))>0
    t,raw,y,err,sec=a.T
    p,q,k,b,h=BODIES[body]
    tl=leo.TCELightCurve(H,t,raw,y,err,p,q,h/24.,planetno={'b':1,'c':2,'outer':3}[body])
    fp=io.StringIO();fa=io.StringIO()
    tl.compute_flux_metrics(leo.STAR,verbose=False)
    with contextlib.redirect_stdout(fa):f1=leo.check_thresholds(tl.metrics,'FA',verbose=True)
    with contextlib.redirect_stdout(fp):f2=leo.check_thresholds(tl.metrics,'FP',verbose=True)
    row=dict(run=lab,bkg=mode,aperture=key,veto=veto,mode=variant,body=body,n=len(t),FA=int(f1),FP=int(f2),
             fa_notes=' | '.join(fa.getvalue().strip().splitlines()),fp_notes=' | '.join(fp.getvalue().strip().splitlines()),**tl.metrics)
    pd.DataFrame([row]).to_csv(file,index=False)
    sel=pd.DataFrame(dict(run=lab,cycle=tl.tran_epochs,SES=tl.SES,rubble=tl.rubble,chases=tl.chases,redchi=tl.redchi2))
    sel.to_csv(L/(lab+'_individual.csv'),index=False)
    if mode in ['plane','ring','simple','column'] and key=='pld25' and veto in ['none','sky500','both'] and body=='outer' and variant in ['mask','local']:
        pd.DataFrame(a,columns='BTJD raw corrected sigma sector'.split()).to_csv(L/(lab+'_data.csv.gz'),index=False)
    print(lab,'FA',int(f1),row['fa_notes'],'FP',int(f2),row['fp_notes'],'MES',round(tl.metrics['MES'],2),
          'events',tl.metrics['new_N_transit'],tl.metrics['N_transit'],'gaps',tl.metrics['N_gap_2.0'],'coverage',tl.rubble.round(2),flush=True)
def gather():
    files=[f for f in sorted(L.glob('*.csv')) if not f.stem.endswith('individual')]
    a=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
    b=pd.concat([pd.read_csv(f.with_name(f.stem+'_individual.csv'))for f in files],ignore_index=True)
    a.to_csv(D/'leo_summary.csv',index=False)
    b.to_csv(D/'leo_individual.csv',index=False)
    print(a.groupby(['body','FA','FP']).size())
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='all':
            for v in ['mask','local','quad','wide','open']:
                for z in ['plane','ring','simple']:
                    test(z,'pld25','none',v)
                    if z!='simple':test(z,'pld25','motion',v)
            for z,k in [('simple','raw20'),('ring','pld20'),('plane','mom25'),('plane','pld025'),('ring','pld025')]:
                for v in ['mask','local']:test(z,k,'none',v)
            test('plane','pld25','two')
            for h in ['b','c']:test('plane','pld25','none','mask',h)
            gather()
        elif arg=='sky':
            for z in ['plane','ring','simple']:
                for threshold in [500,250,350,750]:
                    for h in ['outer','b','c']:
                        test(z,'pld25','sky'+str(threshold),'mask',h)
                for h in ['b','c']:test(z,'pld25','none','mask',h)
                for v in ['open','local','wide']:test(z,'pld25','sky500',v)
            gather()
        elif arg=='column':
            for c in ['both','sky500','none','motion']:
                for h in ['outer','b','c']:
                    for v in ['mask','open','wide','local','quad']:
                        if c!='both' and v not in ['mask','open']:continue
                        test('column','pld25',c,v,h)
            gather()
        elif arg=='total':gather()
        else:test(*arg.split(':'))
