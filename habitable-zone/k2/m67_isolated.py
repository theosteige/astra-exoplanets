"""Exploratory M67 outlier and variability audit on the assigned SFF data."""
import sys
from types import SimpleNamespace
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from sparse_event_kernel import grid,peaks,fit,CAD,mad,shape
from m67_data import authorize,load,roster,RESULT,pin


def audit(digest):
    authorize(digest)
    osc=[];events=[]
    for e,r in roster().items():
        for c in r.train:
            (t,y),_=load(e,c)
            sigma=mad(np.diff(y)[np.diff(t)<1.5*CAD])/np.sqrt(2.)
            clip=np.clip(y,-5*mad(y),5*mad(y))
            f,p=LombScargle(t,clip).autopower(minimum_frequency=2./np.ptp(t),maximum_frequency=8.,samples_per_peak=15)
            i=np.argmax(p)
            osc.append(dict(epic=e,campaign=c,n=len(t),sigma=sigma,robust=mad(y),
                           largest_day=1./f[i],power=p[i],low=np.min(y),high=np.max(y)))
            profiles,raw=grid((t,y),SimpleNamespace(dur_h=r.dur_h,train=(c,)))
            for x in peaks(raw):
                tc=x['tc'];d=x['d'];sg=x['sign']
                a=fit(t,y,sigma,tc,d,sg,1,3.5);b=fit(t,y,sigma,tc,d,sg,2,4.25)
                if not a or not b:continue
                med=np.median([a['depth'],b['depth']])
                rp=r.r*109.076*np.sqrt(max(0.,med)*1.e-6)
                core=(shape(t-tc,d)>.12).sum()
                gap=min(abs(.5*(t[1:]+t[:-1])[np.diff(t)>1.55*CAD]-tc),default=1000.)
                events.append(dict(epic=e,campaign=c,**x,core=core,
                              depth=med,rp=rp,gap=gap,linear_z=a['z'],quadratic_z=b['z'],
                              chi=max(a['chi'],b['chi']),maxshare=max(a['max_contribution'],b['max_contribution']),
                              flare=max(a['near_flare'],b['near_flare'])))
    for tag,rows in [('variability',osc),('isolated',events)]:
        x=pd.DataFrame(rows)
        pin(RESULT/(tag+'.csv'),x.to_csv(index=False,float_format='%.11g').encode())
    print(pd.DataFrame(osc).round(3).to_string(index=False))
    q=x[(x.rp<=2.75)&(x.rp>.22)&(x.core>=4)&(x.linear_z>=4)&(x.quadratic_z>=4)&(x.maxshare<.58)&(x.chi<4.)]
    print(q.groupby(['epic','sign']).size())
    print(x.query('sign==1').groupby(['epic','campaign']).head(1).round(3).to_string(index=False))


if __name__=='__main__':audit(sys.argv[1])
