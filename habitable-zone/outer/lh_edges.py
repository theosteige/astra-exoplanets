"""Stress test each discovery CHEOPS edge against contamination, geometry and incomplete baseline."""
from lh_model import *
def augment(a,data,mode):
    t,y,e,v=data
    tab=a['BJD_TIME']-2457000.
    ind=np.searchsorted(tab,t)
    if np.any(tab[ind]!=t):raise ValueError('bad index')
    roll=np.radians(a['ROLL_ANGLE'][ind]);C=a['CONTA_LC'][ind]
    cols=[g(j*roll)*np.exp(-.035*(j-3)**2)for j in range(4,10) for g in (np.sin,np.cos)]
    if mode in ('interaction','fixeddepth','trim','first','last','short','long'):
        cols.extend(.15*v[:,i]*g(j*roll)for i in(1,2)for j in(1,2)for g in (np.sin,np.cos))
        cols.extend([v[:,-1]**2*.2,v[:,-1]*v[:,1]*.2,v[:,-1]*v[:,2]*.2])
    if mode=='direct':
        # DACE contamination fraction can trace a nearby star. Explore a fixed linear subtraction.
        y=y-(C-np.median(C))*1.e6
        v=v[:,:-1]
    else:v=np.column_stack([v,*cols])
    return (t,y,e,v),C
def run():
    out=[]
    for r,a in arrays(CODE):
        if r['kind']=='2min':continue
        data=clean(a,False)
        for event in enumerate_events(data[0],0):
            k,n=event
            if k not in 'cde':continue
            for mode in ['harmonic','interaction','direct','fixeddepth','trim','first','last','short','long']:
                dat,c=augment(a,data,mode)
                t,y,e,v=dat;d=(t-center(k,n))*1440;dur=DUR[k]
                if mode=='first':keep=(d<0.)|(d>dur*.9)
                elif mode=='last':keep=(d>0.)|(d<-dur*.9)
                elif mode=='trim':keep=(t>t.min()+15/1440)&(t<t.max()-15/1440)
                else:keep=np.ones(len(t),bool)
                if keep.sum()<30:continue
                w={'short':.94,'long':1.06}.get(mode,1.)
                res=profile(tuple(x[keep]for x in dat),event,False,w,{},mode)
                if res is None:continue
                U,W,meta=res;fit=evaluate(U,W,k)[0]
                if mode=='fixeddepth':
                    amp=DEP[k]/(1.+np.median(c));ll=amp*U-.5*W*amp**2
                    p=np.exp(ll-logsumexp(ll));mean=p@LAG
                    fit.update(mean=mean,sd=np.sqrt(p@(LAG-mean)**2),lag=LAG[ll.argmax()],lnbf=logsumexp(ll)-np.log(len(LAG)))
                def edge(j):
                    q=abs(d[keep]-j*dur*.48-fit['mean'])<=18.
                    if q.sum()==0:return 0.
                    x=c[keep][q];return float(np.ptp(x)*1e6)
                out.append(dict(mode=mode,aperture=r['kind'],key=r['key'],planet=k,n=n,mean=fit['mean'],sd=fit['sd'],lag=fit['lag'],lnbf=fit['lnbf'],ingress_conta_ppm=edge(-1),egress_conta_ppm=edge(1),
                     med_conta=np.median(c),raw_rms=np.std(y),first=d[keep].min(),last=d[keep].max(),
                     expected_depth_ppm=DEP[k]/(1+np.median(c)),red=meta['red']))
    write(P/'geometry.csv',out)
if __name__=='__main__':run()
