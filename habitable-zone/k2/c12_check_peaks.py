"""Compare the strongest discovery-arm pair with a later unmasked visible epoch."""
from c12_hole_audit import *


def check():
    authorize(SEAL)
    _,blocks=masked(EPIC)
    profile_grid=profile()
    peaks=pd.read_csv(DEST/'peaks.csv')
    strong=peaks[(peaks.criterion=='soft_z')&(peaks.score>0)].nlargest(2,'score')
    a,b=sorted(strong.center);p=b-a
    assert a>2908.8 and b<2925.
    records=[];flux=[]
    for kind,centers in [('selected',ANCHOR),('offpeak',a+p*np.array([0,1,4]))]:
        for center in centers:
            side=int(center>2952.6);t,y=blocks[side]
            assert t.min()<center<t.max()
            miss=np.diff(t)>CAD*1.5
            gap=np.r_[miss,False]|np.r_[False,miss]
            sigma=max(8.,mad(np.diff(y)[~miss])/np.sqrt(2.))
            hit=measure(t,y,sigma,gap,center,profile_grid)
            w=win(t,y,sigma,center,.172,1,2.70)
            ix=np.searchsorted(t,w.x+center-.1*CAD)
            marked=np.flatnonzero(gap[ix])
            h=np.interp(w.x,profile_grid[0],profile_grid[1],left=0.,right=0.)
            k=precision(w.K,marked,3.*w.sig**2)
            hit.update(kind=kind,depth=-h@k@w.y/(h@k@h),error=1./np.sqrt(h@k@h))
            records.append(hit)
            for i in np.flatnonzero(abs(w.x)<.125):
                flux.append(dict(kind=kind,center=center,bkjd=w.x[i]+center,delta_h=w.x[i]*24,
                     residual_ppm=w.v[i],profile=h[i],next_to_gap=bool(gap[ix[i]])))
    data=pd.DataFrame(records)
    print(data[['kind','center','depth','error','soft_z','hard_z']].to_string(index=False))
    emit(DEST/'depths.csv',data);emit(DEST/'local.csv',pd.DataFrame(flux))


if __name__=='__main__':check()
