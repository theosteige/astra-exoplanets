"""Simultaneous five-star difference-flux estimates and wrong-source probes.
C,D,F follow T-mag order from registrations.csv. All five are in the aperture
bright enough to mimic the event under TRICERATOPS's simplified PSF. The
leave-other-stars-free test permits neighboring stars to vary independently.
"""
from tic197_imgcontrol import *
from scipy.linalg import solve_triangular
FIELD=[0,1,2,3,5]
KINDS=dict(outside={'cov':'outside','radius':4.95},cross={'cov':'outside','radius':4.95,'mode':'cross'},
   raw={'cov':'outside','radius':4.95,'mode':'raw'},plo={'cov':'outside','radius':4.95,'plane':True},
   mixed={'cov':'mix','radius':4.95},short={'cov':'outside','radius':4.95,'span':.365},
   faint={'cov':'outside','radius':4.95,'dm':.25},bright={'cov':'outside','radius':4.95,'dm':-.25})
def project(h):
    R=h.r
    flux_ratio=R.fm[FIELD]/R.fm[0]
    S=h.stars[FIELD].copy()
    # residual core calibration for only the A/B components
    S[2:]=R.prfs[FIELD[2:]][:,h.h]
    H=flux_ratio[:,None]*S
    Z=H@h.W
    C=np.linalg.inv(Z@H.T)
    L=cholesky(C,lower=True);K=solve_triangular(L,C@Z,lower=True)
    # V and q in the unit SNR coordinates
    V=K@h.loss; q=K@H.T
    assert np.linalg.norm(L@q-np.eye(len(q)))<1.e-8
    return V,q
def sect(name,s,step=.068):
    path=DIR/f'source_{name}_{s}.npz'
    if path.exists():
        with np.load(path) as u:return [u[k]for k in ['V','Q','Y','Z','t']]
    kw=KINDS[name];a=data(s)
    X=image(s,**kw)
    V,Q=project(X)
    t=a.t[np.isfinite(a.t)]
    y=[];z=[];times=[]
    for tc in np.arange(t.min()+.23,t.max()-.23,step):
        if abs(tc-a.tc)<max(.67,kw.get('span',.65)+.11):continue
        u=image(s,tc=tc,**kw)
        if u is None:continue
        v,q=project(u);y.append(v);z.append(q);times.append(tc)
    Y=np.array(y);Z=np.array(z)
    np.savez_compressed(path,V=V,Q=Q,Y=Y,Z=Z,t=times)
    return [V,Q,Y,Z,np.asarray(times)]
def apertures():
    z=[]
    for s in CYC:
        r=ref0(s);a=data(s)
        t=(a.d['mask'].astype(int).ravel()&2)>0
        estimate=r.fm*r.prfs[:,t].sum(1)
        goal=1800.*estimate[0]/estimate
        for j in FIELD:
            z.append(dict(sec=s,lab=r.cat.label.iloc[j],tic=r.cat.id.iloc[j],input=r.fm[j],eff=estimate[j]/r.fm[j],captured=estimate[j],
                          frac=estimate[j]/estimate.sum(),required=goal[j]))
    z=pd.DataFrame(z);z.to_csv(DIR/'required_flux.csv',index=False)
    return z
def robust5(x,robust):
    C=x.T@x/len(x)
    if robust:
        for j in range(7):
            d=np.sqrt((x*np.linalg.solve(C,x.T).T).sum(1))
            y=x*np.minimum(1.,3.75/d)[:,None]
            C=y.T@y/len(y)
    return np.linalg.inv(C)
def recover(name,secs,req,robust=True,ns=18000,seed=871043):
    rng=np.random.default_rng(seed);k=len(FIELD)
    Qs=[];Ys=[];Vs=[]
    for s in secs:
        V,Q,Y,Z,t=sect(name,s)
        K=cholesky(robust5(Y,robust),lower=True)
        Vs.append(V@K);Qs.append(K.T@Q);Ys.append(Y[rng.integers(0,len(t),ns)]@K)
    v=np.concatenate(Vs);D=np.concatenate(Qs);B=np.concatenate(Ys,axis=1)
    R=np.linalg.pinv(D)
    ref=ref0(105)
    Y=B@R.T;obs=R@v
    projected=D/np.linalg.norm(D,axis=0)
    scores=.5*np.maximum(v@projected,0.)**2
    tbl=[]
    for j,m in enumerate(FIELD):
        label=ref.cat.label.iloc[m];tic=ref.cat.id.iloc[m];sub=req[req.lab==label]
        # Unit total loss from A in a 100%-throughput aperture translated to star j.
        dmin=1400.*ref.fm[0]/ref.fm[m]
        required=sub.required.median()
        lo,hi=np.quantile(obs[j]-Y[:,j],[.025,.975])
        bproj=B+np.minimum(dmin,1.e6)*D[:,j][None]
        test=.5*np.maximum(bproj@projected,0.)**2
        anyA=(test[:,0]>test[:,j]).mean()if j else np.nan
        wrong=((test[:,0]-test[:,j])>=(scores[0]-scores[j])).mean() if j else np.nan
        f=obs[j]
        sd=np.sqrt((R[j]@R[j]))
        entry=dict(method=name,sect=' '.join(map(str,secs)),robust=robust,lab=label,tic=tic,
           loss=f,err=sd,lo=lo,hi=hi,loss_in_A=f*ref.fm[m]/ref.fm[0],
           solo=(v@D[:,j])/(D[:,j]@D[:,j]),score=scores[j],diff=scores[0]-scores[j],
           required=required,injected=dmin,err_scale=Y[:,j].std(),anyA=anyA,asstrong=wrong,
           worst_emulated=f-Y[:,j].min(),max_frac_A=hi/dmin)
        tbl.append(entry)
    return tbl
def run():
    req=apertures()
    print('required',req.groupby('lab').required.median().to_dict(),flush=True)
    rows=[]
    for name in KINDS:
        sets=[(SECS,True)]
        if name=='outside':sets+=[(SECS,False),((28,95),True),((1,105,106),True)]+[((s,),True)for s in SECS]
        for secs,ro in sets:
            rows.extend(recover(name,secs,req,robust=ro))
            print(name,secs,ro,[round(a['loss'],1) for a in rows[-5:]],flush=True)
            pd.DataFrame(rows).to_csv(DIR/'simultaneous.csv',index=False)
    print(pd.DataFrame(rows[:5]).round(3).to_string(index=False))
if __name__=='__main__':run()
