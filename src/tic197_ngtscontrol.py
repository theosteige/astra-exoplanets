"""WT 813 checks conditional on released NGTS light curves and fixed TESS clock.
Rates for inserted events are descriptive. Multiple comparison windows,
including windows on the same nights, have shared systematics.
"""
from tic197_ground import *
from hip_auxlikelihood import robust
from scipy.linalg import svd
SEEN={-18:2457629,-17:2457669}
@lru_cache(None)
def ref(n):
    return pd.read_csv(D/f'ngts_{n}_primary.csv')
@lru_cache(None)
def pred(n,exp=180.,ns=9):
    r=table().loc[n]
    x=np.arange(-170.,171.)/1440.
    a=pd.DataFrame(dict(btjd=x+r.center_btjd,cycle=n,y=0.,unc=1.,offset_day=x))
    m=models(a,exp,ns)
    return x,m.mean(1)*.72
def profile(n,dx,exp=180.):
    x,y=pred(n,exp)
    return np.interp(dx,x,y,left=0.,right=0.)
def testone(b,n,dx,y=None,ord=1,extra=None,red='reference',exp=180.):
    t=b.btjd.values;e=b.unc.values
    if y is None:y=b.y.values
    m=profile(n,dx,exp)
    g=m/m.max()
    X=basis(t,ord)
    if extra is not None:X=np.column_stack([X,extra])
    z=fixed(t,y,X,e,g,ref=m.max(),red=red)
    inj=fixed(t,y-m,X,e,g,ref=m.max(),red=red)
    inv=fixed(t,y,X,e,g,ref=-m.max(),red=red)
    return dict(cycle=n,night=b.night.iloc[0],N=len(t),n_in=int(sum(m>450)),n_out=int(sum(m<50)),white=np.median(e),
        rms=robust(y),peak=m.max(),dep=z['depth'],dm=z['lo'],dp=z['hi'],snr=z['sc'],obs=z['delta'],
        inject=inj['delta'],inverse=inv['delta'],recovered=inj['depth']-z['depth'],red_rms=z['red_rms'])
def variableb(b,n):
    v=ref(n)
    # Same fractional start and end as actual event night.
    frac=(v.btjd.iloc[0]-table().loc[n].center_btjd)/(v.btjd.iloc[0]-v.btjd.iloc[-1])
    t=b.btjd.values
    cen=t[0]+(t[-1]-t[0])*frac
    x=t-cen;h=abs(x)<1.67/24.
    if sum(h)<.7*v.inside.sum() or sum(~h)<.55*sum(~v.inside):return None
    if n==-18 and min(sum(x<-1.67/24),sum(x>1.67/24))<10:return None
    return x
def timecheck():
    rows=[]
    for night,v in raw().groupby('night'):
        if night in SEEN.values() or len(v)<480:continue
        b=binseries(v).assign(night=night)
        for n in SEEN:
            x=variableb(b,n)
            if x is None:continue
            z=testone(b,n,x)
            rows.append(dict(type='time',id=NG,offset=x[0],**z))
    return pd.DataFrame(rows)
def controls():
    data=pd.read_parquet(R/'ngts_comparison.parquet')
    valid=(data.FLAG==0)&np.isfinite(data.SYSFLUX+data.FLUX_ERR)&(data.SYSFLUX>0.)&(data.FLUX_ERR>0.)
    data=data[valid].sort_values('HJD').rename(columns={'HJD':'hjd','SYSFLUX':'f','FLUX_ERR':'e'})
    data['night']=np.floor(data.hjd).astype(int)
    tag=pd.read_csv(D/'ngts_comparison.csv').set_index('SOURCE_ID')
    out=[]
    for n,night in SEEN.items():
        b=ref(n)
        pool={NG:b}
        for src,r in data[data.night==night].groupby('SOURCE_ID'):
            if len(r)<.88*b.nobs.sum():continue
            h=binseries(r)
            h['night']=night
            pool[src]=h
        print(n,'available',len(pool),flush=True)
        use=[k for k in pool if k!=NG and tag.loc[k,'type']=='control' and robust(pool[k].y)<4500.]
        print(n,'comparison pool',len(use),flush=True)
        F=np.stack([np.interp(b.btjd.values,pool[k].btjd.values,pool[k].y.values)for k in use])
        for i,(src,r)in enumerate(pool.items()):
            tt=r.btjd.values;dx=tt-table().loc[n].center_btjd
            suf='target' if src==NG else tag.loc[src,'type']
            sel=np.array(use)!=src;v=F[sel]
            m=np.median(v,axis=0)
            common=np.interp(tt,b.btjd.values,m)
            if src==NG:
                year=np.interp(tt,b.btjd.values,np.quantile(v,.84,axis=0)-np.quantile(v,.16,axis=0))
                # A small number of modes from standardized comparison residuals
                # to stress-test common, position- and color-dependent effects.
                y=v-np.nanmedian(v,axis=1,keepdims=True)
                scale=1.4826*np.median(abs(y),axis=1)
                A=np.clip(y/scale[:,None],-4.,4.)
                modes=svd(A,full_matrices=False,check_finite=True)[2][:8]
                pd.DataFrame(dict(btjd=tt,obs=r.y,err=r.unc,median=common,spread=year,pred=r.pred_loss,**{f'mode{i}':q for i,q in enumerate(modes)})).to_csv(D/f'ngts_ensemble_{n}.csv',index=False)
                for L in [1,2,3,5,8]:
                    z=testone(r,n,dx,extra=modes[:L].T)
                    out.append(dict(type=suf,id=src,mode='pc'+str(L),**z))
            for how in ['raw','median','fit']:
                y=r.y.values-(common if how=='median'else 0.)
                z=testone(r,n,dx,y,extra=common if how=='fit'else None)
                out.append(dict(type=suf,id=src,mode=how,**z))
        print(n,'done',flush=True)
    return pd.DataFrame(out)
def summarize():
    x=pd.read_csv(D/'ngts_compared.csv');t=pd.read_csv(D/'ngts_othernights.csv')
    rows=[]
    for n in SEEN:
        true=x[(x.type=='target')&(x.cycle==n)]
        for mode in ['raw','median','fit']:
            z=x[(x.type=='control')&(x.cycle==n)&(x['mode']==mode)]
            u=true[true['mode']==mode].iloc[0]
            def score(tag,v):
                rows.append(dict(comparison=tag,mode=mode,cycle=n,N=len(v),true=u.dep,true_gain=u.obs,
                    median=v.dep.median(),robust=robust(v.dep),err=((v.dp+v.dm)*.5).median(),
                    fifth=v.dep.quantile(.05),q95=v.dep.quantile(.95),weaker=(v.inject<=u.obs).sum(),
                    lower=(v.dep+v.peak<=u.dep).sum(),neg=(v.inject<0).sum(),false=(v.obs>0).sum(),med_inj=v.inject.median(),red=v.red_rms.median()))
            score('field',z)
            score('high_prec',z[(z.white>.68*u.white)&(z.white<1.5*u.white)])
            if mode=='raw':
                score('time',t[t.cycle==n])
                score('time_high',t[(t.cycle==n)&(t.white>.68*u.white)&(t.white<1.5*u.white)])
        print(true[['cycle','mode','dep','dm','dp','obs','inverse','red_rms']].round(2).to_string(index=False))
    k=pd.DataFrame(rows);k.to_csv(D/'ngts_control_summary.csv',index=False)
    print(k.round(2).to_string(index=False))
if __name__=='__main__':
    if 'field'in sys.argv:controls().to_csv(D/'ngts_compared.csv',index=False)
    if 'time'in sys.argv:timecheck().to_csv(D/'ngts_othernights.csv',index=False)
    if 'summary'in sys.argv:summarize()
