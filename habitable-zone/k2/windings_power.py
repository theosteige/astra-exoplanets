"""Pause before any independent observation. Forecast power on visible K2 discovery arms only."""
from pathlib import Path
from collections import defaultdict
import sys
import numpy as np
import pandas as pd
from block19_kernel import phase,shape,CAD,mad
from blockedge import split
from joint import win
from gap_projection import precision
from discovery_windings import inputs,ROOT


def shifted_grid(t,config,span):
    """Blind centers, with the original discovery train and both strong dips excluded."""
    cadence=np.arange(t.min()+.45,t.max()-.45,.0671)
    good=abs(phase(cadence,config.p,config.a))>span
    return cadence[good]


def simulated_arm(t,y,config,draws,seed):
    # Use measured test-like clock shape drawn independently at each trial center.
    # Reject all known discovery-side windows before estimating local noise.
    sig=max(8.,mad(np.diff(y)[np.diff(t)<1.5*CAD])/np.sqrt(2.))
    pre=np.r_[np.diff(t)>1.5*CAD,False];post=np.r_[False,np.diff(t)>1.5*CAD]
    centers=shifted_grid(t,config,max(.55,6.*config.d))
    out=[]
    for tc,draw in zip(centers,draws[seed.integers(len(draws),size=len(centers))]):
        p,d,g,h=draw
        rec=dict(center=tc,period=p,duration=d,depth=h,usable=False,info=0.,sensitivity=0.,null=0.,ratio=0.)
        out.append(rec)
        a=win(t,y,sig,tc,1.65*config.d,1,3.1)
        if a is None:continue
        ids=np.searchsorted(t,a.x+tc-.1*CAD)
        assert np.max(abs(t[ids]-tc-a.x))<1.e-7
        suspect=(pre|post)[ids]
        k=precision(a.K,np.flatnonzero(suspect),3*a.sig**2)
        profile=shape(a.x,d,g)
        area=np.sum(profile)*CAD/((1.-g)*d)
        w=profile@k@profile
        if w<=0:continue
        effective=profile>.08
        supported=effective.sum()>=2 and area>=.55
        u=-profile@k@a.y
        retained=w/(profile@a.K@profile)
        rec.update(usable=supported,area=area,n=int(effective.sum()),ratio=retained,info=w,
                   sensitivity=h*np.sqrt(w),null=u/np.sqrt(w),depth_noise=u/w,adjacent=np.sum(suspect&effective))
    return out


def run(epi):
    src,r,inv,arms,cfg=inputs(epi)
    root=ROOT/str(epi)
    df=pd.read_csv(root/'models.csv')
    post=pd.read_csv(root/'posterior.csv.gz')
    seeds=np.random.default_rng(epi+333)
    simulations=[];summary=[]
    masses=['w_rank','w_equal','w_shape_flat']
    for row in df[(df['mode']=='soft')&(df[masses].max(axis=1)>=.001)].to_dict('records'):
        n=row['n'];a=post[post.n==n]
        draw=a[['period_d','duration_d','ingress_fraction','depth_ppm']].to_numpy()
        period=row['p50'];start=inv['left']+.25;end=inv['right']-.25
        refs=np.arange(-1,n+4)
        centers=cfg.a+refs*period
        valid=(centers>=start)&(centers<end)
        y=centers[valid]
        report=dict(n=n,period=period,w=row['w_rank'],w_equal=row['w_equal'],w_shape=row['w_shape_flat'],
            centers=' '.join('%.7f'%tc for tc in y),count=len(y))
        if not valid.any():
            summary.append(report);continue
        # Draw one event noise environment per simulated center from the two training arms.
        sim=[]
        for i,(t,f)in enumerate(arms):
            for v in simulated_arm(t,f,cfg,draw,seeds):
                sim.append({**v,'arm':'LR'[i],'n_cycles':n})
        sims=pd.DataFrame(sim);simulations.extend(sim)
        k=sims.usable.to_numpy()
        w=sims['info'].to_numpy()*k
        h_noise=np.nan_to_num(sims.depth_noise.to_numpy())
        noise=w*h_noise
        count=4096
        index=seeds.integers(len(sims),size=(count,len(y)))
        depth=seeds.choice(draw[:,3],size=count)
        prec=np.sum(w[index],axis=1)
        data=np.sum(noise[index],axis=1)
        z=np.divide(data,np.sqrt(prec),out=np.zeros(count),where=prec>0)
        mean=depth*np.sqrt(prec)
        consistency=mad(z[prec>0])if sum(prec>0)>=50 else np.nan
        report.update(available=np.mean(prec>0),centers_used=k.mean(),noise_scale=consistency,
            predicted_z16=np.quantile(mean,.16),predicted_z50=np.quantile(mean,.50),predicted_z84=np.quantile(mean,.84),
            injected5=np.mean(z+mean>=5.),reverse5=np.mean(-z+mean>=5.),
            halfdepth5=np.mean(z+.50*mean>=5.),uninjected5=np.mean(z>=5.),
            info_left=np.median(sims[sims.arm=='L']['sensitivity']),
            info_right=np.median(sims[sims.arm=='R']['sensitivity']))
        summary.append(report)
    result=pd.DataFrame(summary)
    print(epi);print(result.round(4).to_string(index=False))
    src.emit(root/'planning.csv',result)
    if simulations:src.emit(root/'offphase.csv.gz',pd.DataFrame(simulations))


if __name__=='__main__':run(int(sys.argv[1]))
