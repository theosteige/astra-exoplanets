"""Replay the sealed timing forecast against Sky Patrol and Gaia DR4."""
from external5709 import *
import numpy as np,pandas as pd
def record(label):
    f=REF/(label+'.json.gz')
    data=gzip.decompress(f.read_bytes())
    assert hashlib.sha256(data).hexdigest()==json.loads(f.with_suffix(f.suffix+'.meta').read_text())['sha256']
    return json.loads(data)
def mad(x):return 1.4826022185*np.median(abs(x-np.median(x)))
def delta(t,p,t0):return (t-t0)-np.rint((t-t0)/p)*p
def shape(t,D,exp,shift=0):
    e,p,h,f,d=D
    dt=delta(t,p,e+shift*p)*24
    return np.mean([np.clip((.5-abs(dt+exp/3600*(i/6))/h)/f,0.,1.)for i in range(-3,4)],axis=0)
def marginal(t,exposure):
    # Only points at which at least one posterior draw could predict a dip.
    out=np.zeros(len(t))
    cyc=np.rint((t-m[0])/m[1])
    dt=abs(delta(t,m[1],m[0]))
    used=dt<(.2+max(abs(samples[:,0]-m[0]))+abs(cyc)*np.max(abs(samples[:,1]-m[1])))
    if np.any(used):
        ts=t[used,None]
        out[used]=np.mean(shape(ts,samples.T,exposure)*samples[:,4],axis=-1)/m[-1]
    return out
def igaia():
    a=record('epoch')
    assert str(a['source_id'])==SRC and a['time_scale']=='tdb'
    df=pd.DataFrame(a['columns']);assert df.transit_id.is_unique
    print('Gaia rows',len(df),flush=True)
    rows=[]
    for band in ['g','bp','rp']:
        t=df['bjd_tdb_'+band].to_numpy(float)-2457000
        err=df[band+'_mag_err'].to_numpy(float)
        y=df[band+'_mag'].to_numpy(float)
        sel=(df['q_'+band].values==0)&np.isfinite(t+err+y)&(err>0)
        sel&=abs(delta(t,3.38102268268616,1899.969827))*24>.90*1.90124515
        t,err,y=t[sel],err[sel],y[sel]
        d=delta(t,m[1],m[0])*24
        pred=shape(t,m,44 if band=='g'else 5)
        pool=marginal(t,44 if band=='g'else 5)
        row=dict(band=band,n=len(t))
        if len(t):
            z=abs(d).argmin();m0=np.median(y[pred==0])
            row.update(nearest_hour=d[z],nearest_bjd=t[z]+2457000,intransit=sum(pred>0),possible=sum(pool>0),
                       maximum_expected_loss_ppm=max(pool)*m[-1],scatter_ppm=mad(y)*S,near_ppm=(y[z]-m0)*S,error_ppm=err[z]*S)
        rows.append(row)
    x=pd.DataFrame(rows);x.to_csv(OUT/'gaia_visits.csv',index=False);print(x.round(3).to_string(index=False),flush=True)
    rv=record('velocity')
    assert str(rv['source_id'])==SRC
    r=pd.DataFrame(rv['rv_epochs']['columns'])
    if not len(r):return
    r=r[r.valid&np.isfinite(r.rv+r.rv_error+r.bjd_tdb)&(r.rv_error>0)].copy()
    if len(r)<4:print('only',len(r),'valid RVs');return
    print('RV n',len(r),'range',r.rv.min(),r.rv.max(),'error',r.rv_error.median(),flush=True)
    t=r.bjd_tdb.to_numpy()-2457000
    rows=[]
    for mult in [1.,2.]:
        theta=2*np.pi*(t-m[0])/(mult*m[1])
        for free in [False,True]:
            Z=np.c_[np.ones(len(t)),-np.sin(theta)]
            if free:Z=np.c_[Z,np.cos(theta)]
            W=Z/r.rv_error.values[:,None];Y=r.rv.values/r.rv_error.values
            cov=np.linalg.inv(W.T@W);beta=cov@W.T@Y
            chi=np.sum((Y-W@beta)**2)/(len(t)-len(beta))
            se=np.sqrt(cov[1,1]*max(1.,chi))
            rows.append(dict(multiple=mult,free=free,n=len(t),K_kms=beta[1],sigma_kms=se,signed_z=beta[1]/se,cos_kms=beta[2] if free else 0.,reduced_chisq=chi))
    x=pd.DataFrame(rows);x.to_csv(OUT/'gaia_rv.csv',index=False);print(x.round(4).to_string(index=False),flush=True)
def test_mode(df,mode,bit=0x617):
    sel=(df.quality&bit==0)&(df.detected==1)&np.isfinite(df.bjd+df.mag+df.mag_err)&(df.mag_err>0)
    if mode in ['g','V']:sel&=df.band==mode
    a=df[sel].copy();a['t']=a.bjd-2457000.
    a=a[abs(delta(a.t,3.38102268268616,1899.969827))*24>.90*1.90124515].sort_values('t').copy()
    a['group']=a.camera.astype(str)+'_'+a.band+'_'+np.floor((a.t-130.)/365.25).astype(int).astype(str)
    a['off']=shape(a.t.to_numpy(),m,90.)==0
    a=a[a.groupby('group').off.transform('sum')>=5].copy()
    a['center']=a.group.map(a[a.off].groupby('group').mag.median())
    a['res']=abs(a.mag-a.center)
    a['scatter']=a.group.map(a[a.off].groupby('group').res.median())*1.4826022185
    a=a[(a.scatter>0)&(a.res<=5*a.scatter)].copy()
    if len(a)<10:return []
    t=a.t.to_numpy();w=1./(S*np.maximum(a.scatter.to_numpy(),a.mag_err.to_numpy()))**2
    g,labels=pd.factorize(a.group)
    tot=np.bincount(g,weights=w)
    def center(y):return y-(np.bincount(g,w*y)/tot)[g]
    y=center(a.mag.to_numpy()*S)
    # UTC date boundary approximation (JD noon origin), safe to one light-time near midnight.
    n,night=np.unique(np.floor(t+.5).astype(int),return_inverse=True)
    def calc(x0):
        x=center(x0)
        W=w@(x*x)
        if W<=0:return {}
        d=(w*x)@y/W
        influence=np.bincount(night,weights=w*x*(y-d*x))/W
        er=np.sqrt((influence@influence)*(len(n)/max(1,len(n)-1)))
        h=np.bincount(night,weights=w*x*x)
        ins=x0>0
        return dict(n=len(t),nights=len(n),n_in=sum(ins),days_in=len(np.unique(night[ins])),
            depth=d,nominal=W**-.5,night_err=er,z=d/max(er,W**-.5),
            ln_fixed=W*m[-1]*(d-.5*m[-1]),ln_opposite=W*(-m[-1])*(d+.5*m[-1]),
            night_leverage=h.max()/W,weight=W)
    u=shape(t,m,90.);v=marginal(t,90.)
    fixed=calc(u);post=calc(v)
    print(mode,len(t),fixed,flush=True)
    rows=[]
    if fixed:
        placebo=[calc(shape(t,m,90.,j/512))for j in range(1,512)]
        null=pd.DataFrame([dict(phase=(j+1)/512,**z)for j,z in enumerate(placebo)])
        null.to_csv(OUT/f'placebo_{mode}.csv',index=False)
        sf=float(mad(null.depth.dropna().values))
        fixed.update(valid_phases=int(null.depth.notna().sum()),control_mad=sf,
            rank_fixed=(1+sum(null.ln_fixed>=fixed['ln_fixed']))/(1+null.ln_fixed.notna().sum()),
            rank_z=(1+sum(null.z>=fixed['z']))/(1+null.z.notna().sum()),expected_nominal_z=m[-1]/fixed['nominal'])
        # Injection at the frozen phase with frozen weights. This tests sensitivity, not the hypothesis.
        saved=y.copy();y+=center(u*m[-1]);inj=calc(u);y=saved
        fixed['injected_increment']=inj['depth']-fixed['depth']
        assert abs(fixed['injected_increment']-m[-1])<1.e-5
        if mode=='default':
            use=u>0
            x=center(u)
            details=[]
            for it in np.unique(night[use]):
                ind=night==it
                jj=ind&use
                take=~ind
                # Refit season means when removing that night.
                den=np.bincount(g,weights=w*take)
                def demean(q):return q-(np.bincount(g,weights=w*take*q)/np.maximum(den,1.e-20))[g]
                den0=np.dot(w[take],demean(u)[take]**2)
                depth=np.dot(w[take]*demean(u)[take],demean(y)[take])/den0 if den0>0 else np.nan
                details.append(dict(btjd_day=n[it],n=int(jj.sum()),days_from_mid=np.median(delta(t[jj],m[1],m[0])),loss_ppm=np.average(y[jj],weights=w[jj]),without_night=depth))
            pd.DataFrame(details).to_csv(OUT/'in_nights.csv',index=False)
        rows.append(dict(mode=mode,test='fixed',**fixed))
    if post:rows.append(dict(mode=mode,test='draws',**post))
    return rows
def ground():
    raw=record('ground')
    assert 'BJD_TDB'in raw['header']['columns'][0]['desc']
    assert raw['header']['object']['star_id']==58888729
    df=pd.DataFrame(raw['columns'])
    assert not df.duplicated(['image_num','camera']).any()
    rows=[]
    for mode in ['default','strict','g','V']:
        rows+=test_mode(df,mode,0xffff if mode=='strict'else 0x617)
    x=pd.DataFrame(rows);x.to_csv(OUT/'asassn.csv',index=False)
    print(x[['mode','test','days_in','depth','nominal','night_err','z','control_mad','rank_z','expected_nominal_z']].round(3).to_string(index=False))
if __name__=='__main__':
    check();OUT.mkdir(exist_ok=True,parents=True)
    prior=json.loads((P/'main.json').read_text())
    samples=pd.read_csv(P/'posterior.csv').to_numpy()
    m=np.array([prior[t][2] for t in ['t0_btjd','period_d','duration_h','ingress_fraction','depth_ppm']])
    S=np.log(10.)/2.5*1.e6
    igaia();ground()
