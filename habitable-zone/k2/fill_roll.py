"""Leave-one-window-out checks at every clean 5-cadence post-thruster run in the old C5 discovery."""
import sys,io,gzip
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from fill_ensemble import target,TARGET,HERE,C,heads,product,offline,A,D,sha,read,emit,mad,series,CAD,TC


def source():
    q=target()
    t=q['TIME'];cad=q['CADENCENO'].astype(int);quality=q['SAP_QUALITY'].astype(int)
    assert len(cad)==3663 and np.all(np.diff(cad)==1)
    assert quality[cad==110417]==1048576 and np.all(quality[(cad>=110418)&(cad<=110422)]==0)
    k=read(D/'fill'/'k2.csv')
    r,=k[k.epic==TARGET].itertuples()
    path=A/r.folder/f'{TARGET}_5.npz'
    assert r.campaign==5 and sha(path.read_bytes())==r.FCOR_npz
    with np.load(path,allow_pickle=False)as z:
        times=z['t'];fc=z['f'];flags=z['q'].astype(int)
    b=gzip.decompress((A/'train'/f'{TARGET}_c5.txt.gz').read_bytes())
    assert sha(b)==r.SFF
    u,sf=series(b)
    def near(st,y):
        j=np.rint((st-TC)/CAD).astype(int)+C-cad[0]
        assert j.min()>=0 and j.max()<len(t) and np.all(np.diff(j)>0)
        assert np.nanmax(abs(t[j]-st))<.0001
        v=np.full(len(t),np.nan);v[j]=y;return v
    q['fcor']=near(times,fc);q['everest_quality']=near(times,flags);q['sff']=near(u,sf+1.e6)
    q['fcor'][(np.nan_to_num(q['everest_quality']).astype(np.int64)&(1130799|8192|2048))!=0]=np.nan
    return q


def local(t,y,j,xy,keep,width,degree,cross,tc):
    # Clipped weighted solution on data outside an 8-cadence guard.
    idx=np.where(keep&np.isfinite(y)&(abs(t-tc)<width)&(abs(t-tc)>3.85*CAD))[0]
    if len(idx)<26 or np.sum(t[idx]<tc)<8 or np.sum(t[idx]>tc)<8:return
    sel=np.r_[idx,j];dt=(t[sel]-tc)/width
    a=[np.ones(len(sel)),dt,dt**2]
    if width>1.2:a.extend([dt**3,dt**4])
    if degree:
        vec=xy[sel]-np.median(xy[idx],axis=0)
        vc=np.linalg.svd(vec[:-len(j)],full_matrices=False)[2]
        pos=vec@vc.T
        pos/=np.std(pos[:-len(j)],axis=0)
        p,q=pos.T
        a.extend([p**i for i in range(1,degree+1)])
        if cross:a.extend([q,q*p])
        if width>1.3:a.append(dt*p)
    x=np.array(a).T
    if not np.isfinite(x).all()or not np.isfinite(y[sel]).all():return
    norm=np.nanmedian(y[idx])
    r=(y[sel]/norm-1.)*1.e6
    X=x[:len(idx)]
    w=np.maximum(.06,(1.-dt[:len(idx)]**2)**2)
    weights=w
    for _ in range(5):
        inv=np.linalg.pinv((X.T*weights)@X,rcond=1.e-11)
        beta=(inv@(X.T*weights))@r[:len(idx)]
        err=r-x@beta
        noise=max(1.,mad(err[:len(idx)]))
        weights=w*np.minimum(1.,(3.*noise/np.maximum(np.abs(err[:len(idx)]),1.))**2)
    pred=x[len(idx):].mean(axis=0)
    lever=pred@inv@pred
    depth=-err[len(idx):]
    unc=noise*np.sqrt(1./len(j)+lever)
    return dict(estimate=depth.mean(),unc=unc,z=depth.mean()/unc,lev=lever,scatter=noise,
                n=len(idx),smallest=depth.min(),largest=depth.max(),offsets=' '.join(f'{z:.3f}'for z in depth))


def fit_all():
    z=source()
    t=z['TIME'];cad=z['CADENCENO'].astype(int);quality=z['SAP_QUALITY'].astype(int)
    point=np.stack([z['POS_CORR1'],z['POS_CORR2']],axis=1)
    cent=np.stack([z['MOM_CENTR1'],z['MOM_CENTR2']],axis=1)
    clean=(quality==0)&np.isfinite(t)&np.isfinite(z['SAP_FLUX'])
    indicator=np.where((quality&1048576)!=0)[0]
    models=[('SAP','SAP_FLUX',point,w,d,c)for w in (.78,1.7,3.) for d,c in ((2,False),(3,True),(5,True))]
    models += [('centroid','SAP_FLUX',cent,w,3,True)for w in (.78,1.7,3.)]
    models += [(k,k,point,w,0,False)for k in ('fcor','sff','PDCSAP_FLUX') for w in (.78,1.7)]
    tests=[]
    for i in indicator:
        if i<16 or i+15>=len(t):continue
        j=i+np.arange(1,6)
        if not clean[j].all():continue
        tc=t[j[2]]
        for label,key,x,w,d,c in models:
            ok=clean&np.isfinite(x).all(axis=1)
            q=local(t,z[key],j,x,ok,w,d,c,tc)
            if q is None:continue
            tests.append(dict(key=label,days=w,degree=d,cross=c,reset=cad[i],cadence=cad[j[2]],tc=tc,**q))
    f=pd.DataFrame(tests)
    rows=[]
    for _,g in f.groupby(['key','days','degree','cross']):
        a=g[g.cadence.eq(C)]
        if a.empty:continue
        r=a.to_dict('records')[0]
        b=g[(g.cadence-C).abs()>10]
        q=b[b.lev<=max(1.,r['lev'])]
        r.update(control=len(b),depth_ge=sum(b.estimate>=r['estimate']),score_ge=sum(b.z>=r['z']),
              inverted_ge=sum(-b.z>=r['z']),control_mad=mad(b.estimate),
              qcontrol=len(q),qscore_ge=sum(q.z>=r['z']),qneg_ge=sum(-q.z>=r['z']))
        rows.append(r)
    summary=pd.DataFrame(rows)
    print(summary[['key','days','degree','cross','estimate','unc','z','lev','control','depth_ge','score_ge','inverted_ge','offsets']].round(2).to_string(index=False))
    around=np.abs(cad-C)<=23
    stamps=pd.DataFrame({k:z[k][around]for k in ('TIME','CADENCENO','SAP_QUALITY','everest_quality','SAP_FLUX','SAP_FLUX_ERR','PDCSAP_FLUX','SAP_BKG','POS_CORR1','POS_CORR2','MOM_CENTR1','MOM_CENTR2','fcor','sff')})
    emit(HERE/'post_reset.csv.gz',f)
    emit(HERE/'post_reset_target.csv',summary)
    emit(HERE/'stamp.csv',stamps)


if __name__=='__main__':
    sys.addaudithook(offline)
    fit_all()
