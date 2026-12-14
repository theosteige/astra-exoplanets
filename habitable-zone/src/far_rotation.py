"""Look for faster modulation in discovery data outside the proposed events.

Evidence is diagnostic. Finding an integer multiple in a periodogram is not
sufficient for rejection. Check the direction and size of the apparent depth
predicted from masked data and verify transfer of symmetric additive dips.
"""
import far_search as fs
import far_local
import mixed_review as mr
import pandas as pd
import numpy as np
import sys,math
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar
from scipy.ndimage import median_filter
from scipy.signal import find_peaks

def center(t,P,T):
    return t-T-np.round((t-T)/P)*P
def fast(v,r):
    """Broad diagnostic of persistent sub-day peaks outside transit."""
    m,t,p,s,e=v
    mask=abs(center(t,r.P,r['T']))>max(.75*r.D,.04)
    if mask.sum()<160:return []
    t=t[mask];y=p[mask]/np.median(p[mask])-1.
    b=np.maximum(1.e-6,mr.mad(y))
    y=np.clip(y,-4*b,4*b)
    grid=np.arange(.35,10.,.005)
    l=LombScargle(t,y)
    z=l.power(grid,method='fast',assume_regular_frequency=True)
    peaks=find_peaks(z,distance=3)[0]
    if not len(peaks):return []
    j=peaks[np.argmax(z[peaks])]
    opt=minimize_scalar(lambda x:-l.power(x,method='cython'),bounds=(grid[j]-.005,grid[j]+.005),method='bounded')
    return [m['SECTOR'],opt.x,1./opt.x,-opt.fun,len(t),np.sqrt(max(0.,-opt.fun*len(t)))]
def get_clock(v,r):
    peaks=pd.DataFrame([row for a in v if(row:=fast(a,r))],columns='sec freq P power n sn'.split())
    strong=peaks[peaks.sn>5.25]
    if not len(strong):return peaks,None
    x=strong.freq.to_numpy()
    common=(np.abs(x[:,None]-x)<.022).sum(axis=1)
    z=strong.iloc[np.argmax(common)].freq
    core=strong[np.abs(strong.freq-z)<.022]
    freq=float(core.freq.median())
    return peaks,dict(freq=freq,rot_days=1./freq,repeat=len(core),nvisit=len(v),amplitude=float(core.power.median()),
        integral=int(round(r.P*freq)),difference=float(r.P*freq-round(r.P*freq)))
def mat(t,freq,order,drift):
    u=(t-t.mean())/(t.max()-t.min())
    baseline=np.array([np.ones_like(t),u,u**2,u**3]).T
    angle=2.*np.pi*(t-t.mean())[:,None]*freq*np.arange(1,order+1)
    trig=np.column_stack((np.sin(angle),np.cos(angle)))
    return np.column_stack([baseline,trig,trig*u[:,None]])if drift else np.column_stack([baseline,trig])
def part(a,r,freq,order=2,drift=True):
    m,t,p,s,e=a
    mask=abs(center(t,r.P,r['T']))>max(.75*r.D,.04)
    if mask.sum()<100:return a
    x=mat(t,freq,order,drift)
    cols=[]
    for f in (p,s):
        norm=np.median(f[mask])
        y=f/norm-1
        good=mask.copy()
        for k in range(4):
            fit=np.linalg.lstsq(x[good],y[good],rcond=1e-10)[0]
            de=y-x@fit
            good=mask&(np.abs(de)<5.*max(mr.mad(de[mask]),.00001))
        cols.append(f-norm*(x[:,4:]@fit[4:]))
    return (m,t,*cols,e)
def evolve(v,r,clock,order=2,drift=True,fix=False):
    freq=clock['freq']if not fix else clock['integral']/r.P
    return [part(a,r,freq,order,drift)for a in v]
def inject(v,r,dep):
    result=[]
    for m,t,p,s,e in v:
        x=center(t,r.P,r['T'])/r.D
        h=mr.shape(x,e/86400./r.D,.12)*dep/1.e6
        h[abs(x)>=max(.75,.04/r.D)]=0.
        result.append((m,t,p-h*np.median(p),s-h*np.median(s),e))
    return result
def summary(v,r):
    a=mr.events(mr.spec(v),r.P,r['T'],r.D*1.12)
    return [{**mr.measure(a,k,r.sign),'method':k}for k in ('p','q','s')]
def study(tic,r):
    v=fs.data_for(tic)
    peaks,c=get_clock(v,r)
    if not c:raise ValueError(tic)
    print(tic,c,flush=True)
    ids=dict(tic=tic,sign=int(r.sign),period=r.P,btjd=r['T'],duration=r.D,source_hash=r.sources)
    stats=[]
    for tag,k,drift,fix in [('raw',0,False,False),('stationary',1,False,False),
            ('drift',1,True,False),('two',2,True,False),('integer',2,True,True)]:
        x=evolve(v,r,c,k,drift,fix)if k else v
        for d in summary(x,r):stats.append(dict(ids,model=tag,addition=0,**d))
        if tag in ('two','raw'):
            for dep in (-1000.,1000.):
                y=inject(v,r,dep)
                if k:y=evolve(y,r,c,k,drift,fix)
                for d in summary(y,r):stats.append(dict(ids,model=tag,addition=dep,**d))
    tab=pd.DataFrame(stats)
    print(tab.query("addition==0 & method=='p'")[['model','depth','z','drop','chi']].round(2).to_string(index=False))
    path=fs.RPT/'rotation'
    fs.save(peaks.assign(**ids,**c),path/(str(tic)+'_peaks.csv.gz'))
    fs.save(tab,path/(str(tic)+'_response.csv.gz'))
if __name__=='__main__':
    assert __debug__
    a=far_local.collect()
    for tic in map(int,sys.argv[1:]):
        r=a[(a.tic==tic)&(a.sign==1)&(a.rp<=2.60)&~a.harmonic].iloc[0]
        study(tic,r)

