"""Stress test small-eccentricity architectures against observed timing precision.
This is a consistency diagnostic, not a photodynamical fit or a planet-validation likelihood.
Each draw compares b,c alone or with inner candidate, to same architecture plus outer mass.
The short-period candidate is never counted as a known confirmed planet.
"""
from hip_dynamics import *
from scipy.ndimage import gaussian_filter1d
from scipy.special import ndtr
from scipy.stats import chi2
@lru_cache(None)
def Wscore(k,mode='reference',exclude107=False):
    tab,z=get(k,mode)
    use=tab.sec!=107 if exclude107 else np.ones(len(tab),dtype=bool)
    v=tab[use]
    n=v.cycle.values
    X=np.c_[np.ones(len(n)),(n-n.mean())/np.ptp(n)]
    # Timing errors contain per-event uncertainties and a 2.5-min floor.
    # Small-sample diagnostic only, avoiding significance claims from a Gaussian approximation.
    iv=1./(v.sigma.values**2+2.5**2)
    H=np.linalg.solve((X.T*iv)@X,X.T*iv)
    y=v.dt.values
    r=y-X@(H@y)
    return use,X,H,iv,y,r
def score(k,pred,mode='reference',exclude107=False):
    m,x,h,w,y,r=Wscore(k,mode,exclude107)
    z=pred[m];z-=x@(h@z)
    return float((w@(2.*z*r-z*z))*.5)
def draw_one(rng,i,tag,scale,inner):
    keys=ORDER if inner else ORDER[1:]
    mass=np.array([np.clip(rng.normal(NOMASS[k],MERR[k]),.15,18.) for k in keys])
    ev=rng.normal(0.,scale,(len(keys),2))
    ms=rng.normal(.838,.042);rs=rng.normal(.958,.039)
    if np.hypot(*ev.T).max()>.26:return
    # Exclude initially radial crossing osculating orbits. No stability prior beyond that.
    a=np.array([(BASE[k][1]/365.25)**(2./3.)*ms**(1./3.) for k in keys]);ecc=np.linalg.norm(ev,axis=1)
    if np.any((a*(1.+ecc))[:-1]>=(a*(1.-ecc))[1:]):return
    dct=dict(id=i,test=tag,scale=scale,inner=int(inner),Ms=ms,Rs=rs)
    for k,m,(h,g) in zip(keys,mass,ev):dct.update({k+'_M':m,k+'_h':h,k+'_g':g})
    for label,sz in [('control',len(keys)-1),('outer',len(keys))]:
        z=predict(keys[:sz],mass[:sz],ev[:sz],ms=ms,rs=rs,dt=.23,end=PHOT_END if label=='control' else END)
        if z is None or z['error']>.45:return
        dct[label+'_conv_min']=z['error']
        for k in ['b','c']:
            pred=z['out'][k]['dtobs']
            dct[label+'_'+k+'_rms']=float(np.mean(pred**2)**.5)
            dct[label+'_'+k]=score(k,pred)
            dct[label+'_'+k+'_ex']=score(k,pred,exclude107=True)
            dct[label+'_'+k+'_red']=score(k,pred,mode='red')
            dct[label+'_'+k+'_white']=score(k,pred,mode='white')
            dct[label+'_'+k+'_quad']=score(k,pred,mode='quad')
            if label=='outer':
                for n,dt in zip(project(k)[1],pred):dct[f'{k}_at_{n}']=dt
    t=z['out']['long']
    dct['outer_long']=score('long',t['dtobs'])
    dct['outer_long_max']=np.max(np.abs(t['dtobs']))
    dct['all_long_max']=np.max(np.abs(t['dt']))
    dct['i_osc']=z['planets'][-1].inclination
    dct['proj_P']=z['shift'][-1,1]
    a,b,c,d=t['dtobs']
    dct['jump']=d-c
    for n in [-71,-53,-8,0,1]+list(range(2,30)):
        a=t['dt'][t['cycle']==n]
        if len(a):dct[f'L_at_{n}']=a[0]
    return dct
def run(tag,n,seed,scale,inner):
    p=DEST/(tag+'.parquet');rng=np.random.default_rng(seed)
    start=time.time();rows=[]
    for i in range(n):
        row=draw_one(rng,i,tag,scale,inner)
        if row is not None:rows.append(row)
        if i%400==9 or i+1==n:
            a=pd.DataFrame(rows)
            a.to_parquet(p.with_suffix('.pending'),index=False)
            p.with_suffix('.pending').replace(p)
            print('trial',tag,'total',i+1,'kept',len(a),'time',round(time.time()-start,1),'typical O-C b,c/outer',a[['outer_b_rms','outer_c_rms','outer_long_max']].median().round(2).to_list(),flush=True)
def summarize():
    rows=[];pred=[]
    for p in sorted(DEST.glob('dyn_*.parquet')):
        a=pd.read_parquet(p)
        for e in ['','_ex','_red','_quad','_white']:
            u=(a['control_b'+e]+a['control_c'+e]).values
            v=(a['outer_b'+e]+a['outer_c'+e]).values
            w=softmax(v)
            d=(v-u)
            rows.append(dict(file=p.stem,test=e or 'reference',n=len(a),sig_e=a.scale.iloc[0],inner=a.inner.iloc[0],dlogmix=logsumexp(v)-logsumexp(u),mean=np.mean(d),better=np.mean(d>0.),median=np.median(d),Wmass=w@a.long_M.values,mass=a.long_M.mean(),ESS=1./np.sum(w*w),ttvc=a.outer_c_rms.median(),ttvLpeak=a.outer_long_max.median(),jump05=a.jump.quantile(.05),jump95=a.jump.quantile(.95)))
        v=(a.outer_b+a.outer_c+a.outer_long).values
        w=softmax(v)
        for name in [k for k in a if k.startswith('L_at_')]:
            ts=a[name].to_numpy()
            n=int(name.split('_')[-1])
            j=ts.argsort()
            lo,mid,hi=np.interp([.025,.5,.975],np.cumsum(w[j])-.5*w[j],ts[j])
            pred.append(dict(file=p.stem,n=n,nominal=linear('long',n),prior_lo=np.quantile(ts,.025),prior_med=np.median(ts),prior_hi=np.quantile(ts,.975),low=lo,med=mid,hi=hi))
    q=pd.DataFrame(rows);q.to_csv(DEST/'timing_consistency.csv',index=False)
    pd.DataFrame(pred).to_csv(DEST/'timing_predictions.csv',index=False)
    print(q.query("test=='reference'").round(3).to_string(index=False))
if __name__=='__main__':
    if len(sys.argv)==1:summarize()
    else:
        for j,v in enumerate(sys.argv[1:]):
            n,scale,inner,id=v.split(':')
            run('dyn_'+id,int(n),int(id),float(scale),int(inner))
        summarize()
