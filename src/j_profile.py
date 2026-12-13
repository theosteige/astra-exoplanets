"""Render data for the five TOI-1449 passages with and without known signals.
Displayed points use a baseline from outside the event only. They are not the
posterior input. Preserve the small intervals that TESS did not measure.
"""
from multi_residual import *
from pathlib import Path
from astropy.time import Time
UFIG=Path('figures/toi1449');UFIG.mkdir(exist_ok=True,parents=True)
def points(x,y,s,bin_minutes):
    h=bin_minutes/60.
    q=(abs(x)<6.0)
    m=np.floor(x[q]/h+6./h+1.e-7).astype(int);a=1./s[q]**2
    norm=np.bincount(m,weights=a)
    k=(np.bincount(m)>=max(1,.44*bin_minutes/2)) & (norm>0.)
    mean=lambda t:np.bincount(m,weights=t[q]*a)[k]/norm[k]
    return np.c_[mean(x),mean(y),1./np.sqrt(norm[k]),np.bincount(m)[k]].round(5)
def profile():
    q=cand(J);xx=np.linspace(-6.,6.,289)
    meta=dict(period=q.period,epoch=q.epoch,hours=q.hours,depth=q.depth)
    table={};meas=[];bins=[];models=[];full=[]
    for mode in ['pdc','sap']:
        data=[]
        ev=pd.read_csv(U/'reductions'/f'{J}_events.csv')
        ev=ev[(ev['mode']==mode)&(ev.how=='sub')&~ev.extend]
        obs=list(rvisits(J,mode,'none',binwin=1));klist=known(J)
        for v in [None]+obs:
            merged=v is None
            if merged:continue
            w=prepare_known(v,'sub');outside=abs(w.x)>.75*q.days
            X=basis(w.x,degree=1)
            co=np.linalg.lstsq(X[outside]/w.err[outside,None],w.y[outside]/w.err[outside],rcond=None)[0]
            Y=w.y-X@co
            Y0=v.y-X@co
            x=24.*w.x;err=w.err
            full.append(pd.DataFrame(dict(mode=mode,s=w.s,cycle=w.cy,mid=w.tc,hours=x,raw=Y0,subtracted=Y,err=err,oot=outside)))
            kin=sum(body.depth*template(body,delta(w.tc+xx/24.,body.period,body.epoch),1./720.)for body in klist)
            trans=q.depth*template(q,xx/24.,1./720.)
            models.append(pd.DataFrame(dict(mode=mode,s=w.s,cycle=w.cy,hours=xx,candidate=-trans,known=-kin,combined=-trans-kin)))
            a=ev[ev.s==w.s].iloc[0]
            item=dict(s=w.s,cy=w.cy,t=w.tc,date=Time(w.tc+2457000.,format='jd',scale='tdb').isot[:10],
                    depth=int(round(a.depth)),err=int(round(.5*(a.lo+a.hi))),cov=float(a.coverage),n=int(a.nin))
            meas.append(dict(mode=mode,**item))
            for key,y in [('raw',Y0),('sub',Y)]:
                for b in [20,30,60]:
                    z=points(x,y,err,b)
                    item[key+str(b)]=z[:,:3].round(3).tolist()
                    bins.append(pd.DataFrame(z,columns='hours ppm se n'.split()).assign(s=w.s,cy=w.cy,minutes=b,mode=mode,series=key))
            item['curves']=np.c_[xx,-trans,-kin].round(3).tolist();data.append(item)
        table[mode]=data
    pd.DataFrame(meas).to_csv(UFIG/'amplitudes.csv',index=False)
    pd.concat(bins).to_csv(UFIG/'display_bins.csv',index=False)
    pd.concat(models).to_csv(UFIG/'models.csv',index=False)
    pd.concat(full).to_csv(UFIG/'visits.csv',index=False)
    out=json.dumps(dict(meta=meta,table=table),separators=(',',':'),allow_nan=False)
    p=Path(__file__).with_name('j_profile.html')
    if p.exists():
        (UFIG/'visits.html').write_text(p.read_text().replace('@@DATA@@',out))
    print(pd.DataFrame(meas).round(3).to_string(index=False))
if __name__=='__main__':profile()
