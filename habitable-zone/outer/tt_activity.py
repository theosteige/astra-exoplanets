"""Exploratory rotation and sampling-alias checks on TT088 discovery sectors."""
from tt_joint import *
from tt_chop import best
from scipy.stats import spearmanr
from astropy.timeseries import LombScargle
def baseline(row,seq):
    p=float(row['period']);t0=float(row['epoch_bjd'])-2457000.
    samples=[]
    for sec,t,f,s,c in seq:
        ok=np.isfinite(t+f+s)&(f>0.)&(s>0.)&(abs((t-t0+.5*p)%p-.5*p)>.23)
        ts=t[ok];y=f[ok].astype(float);yy=1.e6*(y/np.median(y)-1.)
        a=s[ok].astype(float);sap=1.e6*(a/np.median(a)-1.)
        # 30-minute medians and sector quadratic detrending.
        bins=np.floor(ts*48).astype(int);split=np.r_[0,1+np.where(np.diff(bins)>0)[0],len(ts)]
        items=np.array([[np.median(v[i:j])for v in [ts,yy,sap]]for i,j in zip(split[:-1],split[1:])if j-i>=9])
        if len(items)<40:continue
        t1=items[:,0];M=np.stack([np.ones(len(t1)),t1-np.mean(t1),(t1-np.mean(t1))**2],axis=1)
        Y=items[:,1:];U=Y-M@np.linalg.lstsq(M,Y,rcond=None)[0]
        s=np.array([robust(a)for a in U.T]);keep=np.all(abs(U)<6.*s[None,:],axis=1)
        samples.append(np.column_stack([t1,U,np.full(len(t1),sec)])[keep])
    return np.concatenate(samples)
def peaks(samples,p,f):
    t=samples[:,0];n=np.ptp(t);grid=np.arange(1./38.,1./.37,1./(n*7.));allrows=[]
    for j,name in [(1,'PDC'),(2,'SAP')]:
        y=samples[:,j]
        ls=LombScargle(t,y);power=ls.power(grid,method='fast',assume_regular_frequency=True)
        out=[]
        for i in np.argsort(-power):
            if any(abs(grid[i]-q['frequency'])<=1.5/n for q in out):continue
            v=grid[i];A,B=ls.model_parameters(v)[1:]
            out.append(dict(source=name,kind='strong',frequency=v,period=1./v,amp=np.hypot(A,B),power=power[i],rayleigh=abs(abs(p*v-round(p*v))-f)*n/p))
            if len(out)==12:break
        for m in range(1,44):
            for s in [1.,-1.]:
                v=(m+s*f)/p;A,B=ls.model_parameters(v)[1:];q=ls.power(v)
                out.append(dict(source=name,kind='timing_alias',frequency=v,period=1./v,amp=np.hypot(A,B),power=q,rayleigh=0.))
        allrows.extend(out)
        print(name,len(t),'strong',[(round(q['period'],5),round(q['amp'],1),round(q['rayleigh'],1))for q in out[:4]],'alias',[(round(q['period'],4),round(q['amp'],1),round(q['power'],4))for q in sorted(out[12:],key=lambda r:-r['power'])[:3]],flush=True)
    return allrows
def run():
    row,blocks=get_inputs();q,x=best()
    seq=get_group(row['tic'],groups()[0]);s=baseline(row,seq)
    rows=peaks(s,float(row['period']),float(q['freq']));write(V/'rotation.csv',rows)
    d=surface(blocks,float(q['width']),float(q['ingress']));shifts=offsets(x,d.n)[0]
    vals=[]
    for b,dt in zip(blocks,shifts):
        u=b.x*b.lim-dt;y=b.p
        side=(abs(u)>130.)&(abs(u)<395.)
        if sum(side)<35 or min(sum(side&(u>0)),sum(side&(u<0)))<10:continue
        X=np.stack([np.ones(len(u)),u/1440.,(u/1440.)**2],axis=1)
        c=np.linalg.lstsq(X[side],y[side],rcond=None)[0];data=y-X@c
        shape=np.clip(.5+(.5*float(q['width'])-abs(u))/float(q['ingress']),0.,1.)
        if shape@shape<25:continue
        depth=-shape@data/(shape@shape)
        vals.append(dict(cycle=b.cycle,sec=b.sec,ttv=dt-x[0]-x[1]*b.cycle/60.,depth=depth,slope=c[1],curve=c[2],level=c[0],noise=b.sp))
    out=[]
    for key in ('depth','slope','curve','level','noise'):
        a=spearmanr([z[key]for z in vals],[z['ttv']for z in vals])
        out.append(dict(proxy=key,n=len(vals),rho=a.statistic,p_raw=a.pvalue))
    write(V/'proxies.csv',vals);write(V/'correlations.csv',out)
    print([(v['proxy'],round(v['rho'],3),round(v['p_raw'],4))for v in out])
if __name__=='__main__':run()
