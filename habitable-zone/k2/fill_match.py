"""Held-out-block local position interpolation on already searched C5, unoptimized."""
import sys
from itertools import product
import numpy as np
import pandas as pd
from fill_roll import source
from fill_ensemble import offline,HERE,C,CAD,emit,mad
SCALES=((.8,.085,.005),(1.5,.12,.01),(3.,.16,.02))
# Here "held out" means local CV inside discovery, never a new validation.


def estimate(t,raw,base,coord,domain,idx,tc,scale):
    tau,h,k=scale
    target=coord[idx]
    v=(coord[base]-target)/np.array([h,k])
    x=(t[base]-t[idx])/tau
    dist=x*x+np.sum(v**2,axis=1)
    use=dist<8.
    if np.sum(use)<20:return
    a,b=v[use].T;c=x[use];s=dist[use]
    mat=np.array([np.ones_like(c),c,c*c,a,a*a,b,a*c]).T
    w0=np.exp(-.5*s); w=w0
    val=raw[base][use]
    for _ in range(5):
        inv=np.linalg.pinv((mat.T*w)@mat,rcond=1.e-11)
        beta=inv@((mat.T*w)@val)
        r=val-mat@beta
        noise=max(1.,1.4826*np.median(np.abs(r-np.median(r))))
        w=w0/(1.+(r/(3.*noise))**2)
    hat=(inv[0]@mat.T)*w
    nearest=int(np.argmin(s))
    return dict(ppm=beta[0]-raw[idx],sign=raw[idx]>beta[0],scatter=noise,weight2=hat@hat,
       weightmax=np.max(np.abs(hat)),n=int(sum(use)),effective=sum(w)**2/sum(w*w),
       in_hull=bool(np.min(a)<=0.<=np.max(a)and np.min(b)<=0.<=np.max(b)),
       cross_before=int(sum((c<0)&(s<1.))),cross_after=int(sum((c>0)&(s<1.))),
       nearest=float(np.sqrt(s[nearest])),dt_nearest=c[nearest]*tau,along_nearest=a[nearest]*h,
       perp_nearest=b[nearest]*k,dist_min=float(np.min(np.hypot(a*h,b*k))))


def run():
    sys.addaudithook(offline)
    z=source()
    t=z['TIME'];cad=z['CADENCENO'].astype(int);quality=z['SAP_QUALITY'].astype(int)
    finite=(quality==0)&np.isfinite(t)&np.isfinite(z['SAP_FLUX'])
    targets=np.where((quality&1048576)!=0)[0]
    allrows=[];events=[]
    for src in ('POS_CORR','MOM_CENTR'):
        xy=np.array([z[src+'1'],z[src+'2']]).T
        clean=finite&np.isfinite(xy).all(axis=1)
        for i in targets:
            if i<16 or i+15>=len(t):continue
            j=i+np.arange(1,6)
            if not clean[j].all():continue
            tc=t[j[2]]
            base=np.where(clean&(abs(t-tc)>3.85*CAD)&(abs(t-tc)<10.))[0]
            if min(sum(t[base]<tc),sum(t[base]>tc))<15:continue
            norm=np.median(z['SAP_FLUX'][base])
            raw=(z['SAP_FLUX']/norm-1.)*1.e6
            offset=xy-np.median(xy[base],axis=0)
            axes=np.linalg.svd(offset[base],full_matrices=False)[2]
            coord=offset@axes.T
            for scale in SCALES:
                tag=dict(src=src,cadence=cad[j[2]],tc=tc,tau=scale[0],along=scale[1],perp=scale[2])
                parts=[]
                for idx in j:
                    a=estimate(t,raw,base,coord,None,idx,tc,scale)
                    if a:parts.append(dict(**tag,offset=int(idx-j[2]),**a))
                allrows.extend(parts)
                if len(parts)!=5:continue
                q=pd.DataFrame(parts)
                err=np.sqrt(np.mean(q.scatter**2*(1.+q.weight2))/5.)
                events.append(dict(**tag,n=len(q),coverage=sum(q.in_hull),min_neff=q.effective.min(),
                    max_weight=q.weightmax.max(),largest_offset=q.dist_min.max(),avg=q.ppm.mean(),err=err,
                    score=q.ppm.mean()/err,low=q.ppm.min(),worst=q.ppm.max(),template=' '.join(f'{s:.1f}'for s in q.ppm)))
    f=pd.DataFrame(events)
    result=[]
    for _,b in f.groupby(['src','tau']):
        h=b[b.cadence.eq(C)].to_dict('records')
        if not h:continue
        r,=h
        control=b[(b.cadence-C).abs()>10]
        result.append(dict(**r,training=len(control),signed_larger=sum(control.score>=r['score']),inverse_larger=sum(-control.score>=r['score']),
            control_mad=mad(control.avg),median=control.avg.median(),score_mad=mad(control.score)))
    df=pd.DataFrame(result)
    print(df[['src','tau','avg','err','score','coverage','min_neff','max_weight','training','signed_larger','inverse_larger','control_mad','template']].round(3).to_string(index=False))
    emit(HERE/'interpolation.csv.gz',f)
    emit(HERE/'interpolation_target.csv',df)
    w=pd.DataFrame(allrows)
    emit(HERE/'interpolation_support.csv',w[w.cadence.eq(C)])


if __name__=='__main__':run()
