"""Signed clock predictive checks and alternative alias diagnostics before any reserve."""
from clocks import *
from habitability import estimates
from scipy.signal import find_peaks
from astropy.timeseries import LombScargle
def rival(clock,cs,d):
    ep,p=clock['epoch'],clock['period'];sgn=clock['sign']
    scores=[]
    for q in cs:
        t=q.time;y=q.y-np.median(q.y);mask=abs((t-ep+.5*p)%p-.5*p)>1.0*d/24.
        f,L=LombScargle(t[mask],y[mask]).autopower(minimum_frequency=.025,maximum_frequency=min(11.,.4/q.dt),samples_per_peak=8)
        ids=np.argsort(-L);i=ids[0]
        support=round(p*f[i])
        assess=abs(p*f[i]-support)
        scores.append(dict(sec=q.sec,dominant_period=1/f[i],power=L[i],near_integer=support,mismatch=assess,sig=q.sig,bank=q.bank,detrended=q.corrected,rotation=q.periodic,removed=1./q.freq if q.periodic else None))
    return scores
def conduct(idx,j,work):
    g=list(work)[idx-1];r,m,cs=load(g,work)
    a=saved(g,'checks')['tests'][j];tic=m['ids'][0]
    assert a['sign']==1
    d,p,ep=[a[k]for k in ['dur','period','epoch']]
    raw=data_for(cs);clock,t=distribution(raw,ep,p,d,r.rad)
    area=estimates(r,tic,p,a['depth'])
    point_train=point(raw,clock);joint_train=marginalized(raw,clock,1024)
    cov=predictions(clock)
    near=[v for v in cov if 3850<v['btjd']<4340];med=float(np.median([v['sigma_minutes']for v in near]))
    secs=sorted([q.sec for q in cs]);pred=[v for v in cov if 3800<v['btjd']<4330]
    if not pred:pred=cov[:1]
    print('DIAGNOSTIC',idx,tic,'period',p,'d',round(d,3),'edge mass',round(clock['edge_mass'],4),'clock sd min',round(med,2),'frac',round(med/60/d,3),'point',round(point_train['adjusted'],3),'int',round(joint_train['adjusted'],3),flush=True)
    extra=[]
    for k in range(2,21):
        if p/k<8*d/24:continue
        v,epochs=measure(raw,ep,p/k,d,.10,1,exclude=k)
        if v['n']:extra.append(dict(factor=k,period=p/k,**v))
    rot=rival(clock,cs,d)
    print('short aliases',[(v['factor'],round(v['z'],2),v['n'])for v in sorted(extra,key=lambda j:-j['z'])[:3]],'stellar modulation',[(v['sec'],round(v['dominant_period'],4),round(v['power'],4),round(v['mismatch'],2)) for v in rot],flush=True)
    opp=max((p for p in saved(g)['peaks']if p['sign']==-1),key=lambda v:v['rank'])
    print('brightening',opp['rank'],opp['period'],opp['epoch'],opp['duration'],flush=True)
    mpath=Path('timing');mpath.mkdir(exist_ok=True)
    dump(dict(g=g,tic=tic,idx=idx,j=j,test_clock=clock,shift_minutes=med,scenarios=area,point=point_train,joint=joint_train,additional=extra,rotation=rot,opposite=opp),mpath/f'{g}_{j}.json.gz')
if __name__=='__main__':
    w=jobs()
    for term in sys.argv[1:]:conduct(*map(int,term.split('.')),w)
