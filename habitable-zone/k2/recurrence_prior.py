"""Endpoint-conditioned, two-clock forecast for EPIC 212456147 on C6 only."""
from pathlib import Path
import json,gzip,sys
import numpy as np
import pandas as pd
from scipy.stats import qmc,truncnorm
from scipy.special import log_ndtr,logsumexp
from sparse_event_search import load,inputs,OUT
from sparse_event_kernel import geometry
from joint import CAD,shape,mad
from nearby_catalog import pin
from acquire import sha

EPIC=212456147
SPARSE='ff81c19b99b03f3a06a348a474e82403cffcfaf44da49b6fdcb2c1e5f5a817fc'
RELEASE='4efb36e59da8a666239293a3c15bcfa71ccea32e74d48096573f8fe4a220ee0b'
DEST=OUT/str(EPIC)
MODES={'FCOR':(1,1024),'FCOR2':(2,512),'SFF':(1,512)}
LABELS=['epoch_bkjd','period_d','duration_d','ingress_fraction','depth_ppm']
CYCLES={'short':(31,32),'long':(16,)}
N=2048


def save(name,rows):
    b=pd.DataFrame(rows).to_csv(index=False,float_format='%.15g',lineterminator='\n').encode()
    if name.endswith('.gz'):b=gzip.compress(b,compresslevel=6,mtime=0)
    pin(DEST/name,b)


def discovery():
    meta=(OUT/'release.json').read_bytes()
    assert sha(meta)==RELEASE
    for key,value in json.loads(meta).items():assert sha(Path(key).read_bytes())==value
    m=load(SPARSE)
    star=m[EPIC]
    assert star.train==(6,)and star.test==(17,)and not star.control
    cuts=pd.read_csv(OUT/'double.csv.gz')
    row=cuts[(cuts.epic==EPIC)&(cuts.sign==1)]
    assert len(row)==1 and row.cycles.item()==2
    _,f,s,_=inputs(EPIC,6)
    _,t,y,sig,gap,q=f[0]
    _,u,v,sig2=s[0]
    mask=q==0
    return star,row.iloc[0],{'FCOR':(t[mask],y[mask],sig),'SFF':(u,v,sig2)}


def frame(t,f,s,tc,d,degree):
    # Retain the sampled shoulder in the downlink gap even if total template
    # coverage is extremely low. No support cut on central samples.
    k=abs(t-tc)<max(.33,d*4.25)
    x=t[k]-tc;y=f[k]-np.median(f[k])
    clear=abs(x)>(1.42*d+.5*CAD)
    if min(sum(clear&(x>0)),sum(clear&(x<0)))<4:return
    X=np.vander(x/max(.33,d*4.25),degree+1,increasing=True)
    keep=clear.copy()
    for _ in range(3):
        r=y-X@np.linalg.lstsq(X[keep],y[keep],rcond=None)[0]
        scale=max(s,mad(r[keep]))
        keep=clear&(abs(r)<5.*scale)
        if min(sum(keep&(x>0)),sum(keep&(x<0)))<4:return
    take=keep|~clear
    X=X[take];y=y[take];x=x[take]
    white=max(s,.55*mad(np.diff(r[take])))
    red=max(0.,scale**2-white**2)**.5
    V=white**2*np.eye(len(y))+red**2*np.exp(-abs(x[:,None]-x[None,:])/max(.025,.40*d))
    Q=np.linalg.inv(V);b=Q@X;K=Q-b@np.linalg.solve(X.T@b,b.T)
    core=abs(x)<=1.6*d+.5*CAD
    return x[core],K[core][:,core],(K@y)[core],white,red


def infer(star,row,data,mode,j,n=15):
    degree,count=MODES[mode]
    a,b,d=row.a,row.b,row.d
    t,y,s=data[mode[:4] if mode.startswith('FCOR')else mode]
    seed=EPIC+{'FCOR':0,'FCOR2':1024,'SFF':2048}[mode]
    grid=qmc.Sobol(5,scramble=True,seed=seed).random_base2(n)
    g=grid.T;l=(g[0]-.5)*1.12;r=(g[1]-.5)*1.12;h=.035+.315*g[2]
    width=d*.57*(1.60/.57)**g[3]
    epoch=a+l*d
    period=(b-a+d*(r-l))/j
    den=np.full(len(l),1./4500.**2);num=np.zeros(len(l))
    log=[]
    for i in range(j+1):
        tc=a+(b-a)*i/j;dt=((1.-i/j)*l+(i/j)*r)*d
        w=frame(t,y,s,tc,d,degree)
        if w is None:
            assert 0<i<j
            log.append(dict(source=mode,cycles=j,j=i,tc=tc,status='no supported baseline'))
            continue
        x,K,ky,white,red=w
        z=shape(x[None,:]-dt[:,None],width[:,None],h[:,None])
        info=np.einsum('ij,ij->i',z,z@K)
        match=-z@ky
        den+=info;num+=match
        template=shape(x,d)
        support=template.sum()*CAD/(.87*d)
        log.append(dict(source=mode,cycles=j,j=i,tc=tc,status='modeled',white=white,red=red,
                        core_points=len(x),support=support,information_ratio=np.median(info)*s**2))
    sig=den**-.5
    S=num*sig
    depth=truncnorm.ppf(g[4],-S,np.inf,loc=num/den,scale=sig)
    ratio,geo=geometry(period,width,star,depth)
    gp=np.log(geo)-(8./3.)*np.log(period/(b-a))-np.log(j)
    like=.5*S**2+log_ndtr(S)+np.log(2.*sig/4500.)
    w=gp+like
    weight=np.exp(w-logsumexp(w));eff=1./(weight@weight)
    rng=np.random.default_rng(seed)
    indices=np.searchsorted(np.cumsum(weight),(np.arange(count)+rng.uniform())/count)
    pred=np.c_[epoch,period,width,h,depth][indices]
    stat=dict(source=mode,cycles=j,ess=eff,ln_conditional=logsumexp(w)-logsumexp(gp),
              ln_relative=logsumexp(w)-np.log(len(gp)),n_proposals=len(gp))
    return stat,pred,log


def read(name):
    z=pd.read_csv(DEST/(name+'.csv.gz'))
    arr=z[LABELS].to_numpy()
    assert arr.shape==(N,5) and np.all(np.isfinite(arr))and np.min(arr[:,4])>0
    assert np.all((arr[:,1]>31.)&(arr[:,1]<32.))if name=='short'else np.all((arr[:,1]>62.)&(arr[:,1]<64.))
    return arr


def run():
    star,row,streams=discovery()
    DEST.mkdir(exist_ok=True,parents=True)
    evidence=[];contacts=[];summary=[];posts={'short':[],'long':[]}
    for mode in MODES:
        stats=[]
        for j in range(1,6):
            w,x,log=infer(star,row,streams,mode,j)
            contacts+=log;stats.append(w)
            if j<=2:
                name='short'if j==2 else'long'
                assert w['ess']>100
                posts[name].append(pd.DataFrame(x,columns=LABELS).assign(source=mode))
        total=logsumexp([s['ln_relative']for s in stats])
        evidence.extend([dict(**s,relative_share=np.exp(s['ln_relative']-total))for s in stats])
    save('discovery_windows.csv',contacts)
    save('alias_sensitivity.csv',evidence)
    for name,z in posts.items():
        y=pd.concat(z,ignore_index=True)
        save(name+'.csv.gz',y)
        for tag in ['all',*MODES]:
            arr=(y if tag=='all'else y[y.source==tag])[LABELS].to_numpy()
            for key,a in [*zip(LABELS,arr.T),*((f'bkjd_{k}',arr[:,0]+arr[:,1]*k)for k in CYCLES[name])]:
                q=np.quantile(a,[.005,.025,.16,.5,.84,.975,.995])
                summary.append(dict(alias=name,source=tag,key=key,n=len(a),sd=np.std(a),
                                     lo99=q[0],lo95=q[1],lo68=q[2],median=q[3],hi68=q[4],hi95=q[5],hi99=q[6]))
    save('summary.csv',summary)
    for name in posts:read(name)
    print(pd.DataFrame(summary).query('source=="all"').round(6).to_string(index=False))
    print(pd.DataFrame(evidence).round(4).to_string(index=False))


if __name__=='__main__':run()
