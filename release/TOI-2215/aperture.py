"""Recreate the data supplied to TRICERATOPS from the individual target pixels.

Camera weights use an out-of-event scene model frozen in aperture.npz.
The earlier-period templates are fixed at the saved discovery parameters.
No points from the forecast test (S13) enter these fits.
"""
from pathlib import Path
from types import SimpleNamespace
import numpy as np, pandas as pd, json
from localize import frames
from search import mad,delta
from measure import transit,template,basis,body
from audit import require
D=Path(__file__).resolve().parent
V=D/'validation'
def series(u,a,i):
    w=a.q[i]
    raw=u.raw.astype(float)-u.sky[None,:]
    y=(np.nan_to_num(raw)@w)*1.e6
    err=np.sqrt(np.nan_to_num(u.err.astype(float)**2)@(w*w))*1.e6
    resp=w@a.stars
    require(abs(resp[0]-1.)<1.e-8,'target flux normalization')
    x=u.t-u.tc
    dt=float(a.dt)
    m=body(0)
    outside=abs(x)>.68*m.days
    inc=np.ones(len(x),bool)
    for h in [body(1),body(2)]:
        z=delta(u.t,h.period,h.epoch)
        t=template(h,z,dt)
        inc&=abs(z)>.85*h.days
        if (t>.02).any():y+=t*h.depth*resp[0]
    good=outside[1:]&outside[:-1]&(np.diff(x)<1.6*dt)
    if good.sum()>8:
        e=mad(np.diff(y)[good])/np.sqrt(2.)
        err*=max(.8,e/np.median(err))
    model=transit(x,m.period,m.k,m.b,m.days,m.u,m.v,exp=dt,n=13)
    return SimpleNamespace(x=x,inc=inc,sec=int(u.sector),y=y,err=err,model=model,dt=dt,
              pos=a.pos-np.mean(a.pos,axis=0),sky=a.sky-a.sky.mean(),wide=resp[1])
def fold(data,tag):
    m=body(0)
    pieces=[]
    for d in data:
        if tag.endswith('94off') and d.sec==94:continue
        X=np.column_stack([basis(d.x,2 if 'Q' in tag else 1),d.pos])
        if 'S' in tag:X=np.column_stack([X,d.sky])
        inc=d.inc if 'M' in tag else np.ones(len(d.x),bool)
        out=inc&(abs(d.x)>.69*m.days)
        coef=np.linalg.lstsq(X[out]/d.err[out,None],d.y[out]/d.err[out],rcond=1.e-9)[0]
        pieces.append(pd.DataFrame(dict(t=d.x,w=d.err**-2,flux=d.y-X@coef,model=d.model,exp=d.dt))[inc])
    a=pd.concat(pieces,ignore_index=True).sort_values('t')
    a=a[abs(a.t)<1.25*m.days]
    minutes=4. if 'F' in tag else 8.
    target=a.w.sum()/(m.days*2.50*1440/minutes)
    idx=np.floor((a.w.cumsum()-.5*a.w-a[a.t<0].w.sum())/target+.5).astype(int)
    bins=[]
    for j,u in a.groupby(idx):
        if u.w.sum()<=.65*target:continue
        w=u.w/u.w.sum()
        t=u.t@w
        width=np.sqrt(((u.t-t)**2+u.exp**2/12.)@w*12.)
        bins.append(dict(t=t,n=len(w),flux=1.+(u.flux@w)*1.e-6,model=u.model@w,
                         sigma=u.w.sum()**-.5,width=width,wt=u.w.sum()))
    b=pd.DataFrame(bins)
    noise=max(((b.flux-1.)*1.e6-b.model).std(),b[abs(b.t)>.64*m.days].flux.std()*1.e6,b.sigma.median())
    return b,noise
def check():
    counts=0
    with np.load(D/'inputs/aperture.npz',allow_pickle=False) as cam:
        rows=[[],[]]
        masks=[{},{}]
        for j,u in enumerate(frames()):
            if int(u.sector)==13:continue
            key=str(j)+'_'
            a=SimpleNamespace(**{k[len(key):]:cam[k]for k in cam.files if k.startswith(key)})
            for i in range(2):
                rows[i].append(series(u,a,i))
                xy=np.column_stack(np.unravel_index(u.sel[a.q[i]!=0],u.shape))[:,::-1].tolist()
                masks[i][str(int(u.sector))]=xy
    for i,prefix in enumerate(['core','outer']):
        require(len(rows[i])==7,'missing event')
        for suffix in ['', 'Q', 'M', 'S', 'F', 'M94off']:
            tag=prefix+suffix
            info=json.loads((V/('fit_'+tag+'.json')).read_text())
            for s,x in info['pixels'].items():require(masks[i][s]==x,'mask disagreement')
            b,noise=fold(rows[i],tag)
            ref=pd.read_csv(V/('fold_'+tag+'.csv'))
            require(len(b)==len(ref)==info['nbin'],'bin count disagreement')
            for col in b.columns:
                np.testing.assert_allclose(b[col],ref[col],rtol=5.e-9,atol=1.e-11,err_msg=tag+' '+col)
            require(abs(noise-info['use'])<.001,'noise disagreement '+tag)
            if not suffix:print(f'{tag}   {len(b)} bins, {noise:.2f} ppm adopted uncertainty, wide-star relative response {np.median([d.wide for d in rows[i]]):.4f}')
            counts+=1
    print(f'Reproduced masks, model, time bins, fluxes and noise for {counts} aperture reductions.')
if __name__=='__main__':check()
