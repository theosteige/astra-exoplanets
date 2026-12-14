"""Retrospective diagnostic only. The failed blind tests remain final.
Run from the same workspace as temper_test, with the spent ledgers for the named stars.
"""
from pathlib import Path
from scipy.optimize import minimize
from scipy.signal import medfilt
from celerite2 import GaussianProcess,terms
from astropy.timeseries import LombScargle
import pandas as pd,numpy as np,json
import temper_test as tt
import temper_discovery as td
import sys
KIC=int(sys.argv[1])
BATCH={10959297:'fourteenth'}[KIC]
HERE=td.TOP/'reports'/'temper_followup'/str(KIC)
def data():
    tt.wire()
    stars,v,book,base=tt.kt.validate(BATCH)
    [a]=[s for s in book['targets']if s['KIC']==KIC]
    [pred]=[j for j in a['trials']if j['sign']==1]
    rec={m['QUARTER']:m['sha256']for m in json.loads((base/'blind'/'receipts.json').read_bytes()) if m['KEPLERID']==KIC}
    assert sorted(rec)==sorted(a['test'])
    parts=td.recover(stars[KIC],v,False)
    for q in a['test']:
        parts.append(tt.kt.reserved(KIC,q,v['quarter_dates'],rec[q]))
    assert len({m['QUARTER'] for m,*_ in parts})==len(parts) and len(parts)>=10
    return parts,pred,a['test']
def phase(t,T,P):return (t-T+P/2)%P-P/2
def mad(a):return 1.4826*np.median(abs(a-np.median(a)))
def cook(t,y):
    # Preserve secular variations, remove isolated excursions in either direction.
    good=np.ones(t.size,dtype=bool)
    for p,t0,d in td.known(KIC):
        good&=abs(phase(t,t0,p))>1.65*d
    t=t[good]; y=(y[good]/np.median(y[good])-1)*1e6
    n=mad(np.diff(y)[np.diff(t)<.03])/np.sqrt(2)
    highpass=y-medfilt(y-np.median(y),kernel_size=11)-np.median(y)
    ok=abs(highpass)<7*n
    return t[ok],y[ok],n
def model(t,x):
    f,a,r,b,s=np.exp(x)
    cp=terms.Matern32Term(sigma=a,rho=r)+terms.Matern32Term(sigma=b,rho=s)
    gp=GaussianProcess(cp,mean=0)
    gp.compute(t,yerr=f)
    return gp
def fit(t,y,n,mask):
    tx=t[mask]
    yy=y[mask]-np.median(y[mask])
    def loss(x):
        try:
            gp=model(tx,x)
            z=-gp.log_likelihood(yy)
            return z if np.isfinite(z) else 1.e30
        except Exception:return 1.e30
    start=np.log([n,n,.23,max(n,np.std(yy)),8])
    bounds=np.log([[n*.5,n*2],[1,500], [.06,2.],[5,9.e4],[2.1,45.]])
    res=minimize(loss,start,method='L-BFGS-B',bounds=bounds,options={'maxiter':70})
    assert np.isfinite(res.fun) and res.fun<1.e30
    gp=model(t,res.x)
    x=(t-np.mean(t))/np.std(t)
    F=np.column_stack([np.ones(len(t)),x,x*x])
    z=gp.apply_inverse(F)
    L=np.linalg.solve(F.T@z,z.T)
    def inv(a):return gp.apply_inverse(a)-z@(L@a)
    return inv,np.exp(res.x),res.success
def shapes(t,c,d,b=.1):
    # Analytic rectangular-exposure average of a trapezoid with support d.
    w=.0204335982
    a=d*b
    u=t[:,None]-np.atleast_1d(c)+d/2
    def integ(x):
        return np.where(x<0,0.,np.where(x<a,x**2/(2*a),np.where(x<d-a,x-a/2,
                np.where(x<d,d-a-(x-d)**2/(2*a),d-a))))
    return (integ(u+w/2)-integ(u-w/2))/w
def measure(inv,iy,t,c,d,b=.1):
    def block(cs):
        h=shapes(t,cs,d,b)
        prec=np.sum(h*inv(h),axis=0)
        yy=-iy@h
        sig=1/np.sqrt(np.maximum(prec,1.e-30))
        return np.column_stack([cs,yy*sig**2,sig,yy*sig,h.sum(0)*.0204335982/((1-b)*d)])
    return np.concatenate([block(x)for x in np.array_split(c,(len(c)+31)//32)])
def run():
    parts,p,held=data()
    T=p['btjd'];P=p['period'];D=p['hours']/24
    info=[];grid=[];compare=[];noise=[];rotd=[];aliases=[];local=[];blocks=[]
    for m,t,flux,sap in parts:
        q=m['QUARTER']
        center=T+P*int(round((np.mean(t)-T)/P))
        tx,y,n=cook(t,flux)
        off=abs(tx-center)>D
        xx=tx[off];yy=y[off]
        rot=yy-np.polyval(np.polyfit(xx-xx.mean(),yy,2),xx-xx.mean())
        ls=LombScargle(xx,rot);freq=np.geomspace(1/40,1/.5,1800);pw=ls.power(freq)
        rotd.append([q,q in held,1/freq[np.argmax(pw)],max(pw),np.std(rot),mad(rot),n])
        for series,f in [('pdc',flux),('sap',sap)]:
            if series=='sap' and not t[0]<center<t[-1]:continue
            tx,y,n=cook(t,f);off=abs(tx-center)>D
            iv,h,ok=fit(tx,y,n,off);iy=iv(y)
            noise.append([series,q,*h,ok])
            for factor in [1,2,3,4,5,6,7,8,9,10,11,12]:
                if series!='pdc':continue
                per=P/factor
                for c in T+np.arange(-90,91)*per:
                    if tx[0]<c<tx[-1]:
                        _,dep,sig,z,cov=measure(iv,iy,tx,np.array([c]),D)[0]
                        aliases.append([q,q in held,factor,c,abs(phase(c,T,P))>.01,dep,sig,z,cov])
            if not tx[0]<center<tx[-1]:continue
            for width,b in [(D,.10),(D*.70,.10),(D,.40),(D*.4,.1)]:
                _,dep,sig,z,cov=measure(iv,iy,tx,np.array([center]),width,b)[0]
                info.append([series,q,q in held,width,b,center,dep,sig,z,cov])
            zz=(tx-center)/D
            present=abs(zz)<.5
            if sum(present)<12:continue
            for nside in (1.2,1.6,2.,2.3,2.6,3.05,3.5,4.,4.5,5.):
                for power in (1,2,3):
                    ok=abs(zz)<nside
                    if ok.sum()<30:continue
                    h=shapes(tx[ok],[center],D)[:,0]
                    h=-np.column_stack([h,np.vander(zz[ok],power+1)])
                    fit0=np.linalg.lstsq(h,y[ok],rcond=None)[0]
                    sig=np.sqrt(np.linalg.inv(h.T@h)[0,0])*mad(np.diff(y[ok]))/np.sqrt(2.)
                    local.append([series,q,q in held,nside,power,ok.sum(),fit0[0],sig,fit0[0]/sig])
            for start in np.arange(-4,4,.25):
                ok=(zz>=start)&(zz<start+.25)
                if ok.sum()>0:
                    blocks.append([series,q,q in held,start,ok.sum(),np.median(y[ok])-np.median(y[abs(zz)<4])])
            times=np.arange(tx[0]+D,tx[-1]-D,.076)
            times=times[abs(times-center)>D*1.5]
            vals=measure(iv,iy,tx,times,D);vals=vals[vals[:,4]>.84]
            for c,dd,ss,zz,cov in vals:compare.append([series,q,c,dd,ss,zz,cov])
            center_grid=center+np.arange(-60,61)*.01
            for width in [D,.70*D,.40*D]:
                for c,dd,ss,zz,cov in measure(iv,iy,tx,center_grid,width):
                    grid.append([series,q,width,c-center,dd,ss,zz,cov])
    HERE.mkdir(parents=True,exist_ok=True)
    for name,cols,items in [('event','series q held duration ingress tc depth error z coverage',info),
                ('local','series q held nside degree n depth formal_error formal_z',local),
                ('blocks','series q held start count ppm',blocks),
                ('periods','q held strongest_d power rms mad white',rotd),('noise','series q white a rho b tau converged',noise),
                ('scan','series q center depth error z coverage',compare),('profile','series q days offset_d depth error z coverage',grid),
                ('aliases','q held divisor tc extra depth error z coverage',aliases)]:
        x=pd.DataFrame(items,columns=cols.split())
        x.to_csv(HERE/(name+'.csv'),index=False,float_format='%.10g')
    print(pd.read_csv(HERE/'event.csv').iloc[::4].round(2).to_string(index=False))

from scipy.stats import chi2
def analyze():
    loc=td.C/BATCH
    forecast=json.loads((loc/'prospective.json').read_bytes())['targets']
    [trial]=[s for a in forecast if a['KIC']==KIC for s in a['trials']if s['sign']==1]
    event=pd.read_csv(HERE/'event.csv')
    null=pd.read_csv(HERE/'scan.csv')
    aliases=pd.read_csv(HERE/'aliases.csv')
    output=[]
    main=event[np.isclose(event.duration,trial['hours']/24)&event.ingress.eq(.1)&event.coverage.gt(.7)]
    for r in main.itertuples(index=False):
        t=null[(null.series==r.series)&(null.q==r.q)]
        z=t.z
        # Matched linear response conditional on fitted noise, masks and fixed times.
        power=trial['depth_ppm']/t.error
        output.append(dict(series=r.series,quarter=r.q,reserve=r.held,depth=r.depth,
            err=r.error,z=r.z,coverage=r.coverage,control_count=len(t),
            dim=(1+(z>=r.z).sum())/(1+len(t)),inverse=(1+(-z>=r.z).sum())/(1+len(t)),
            spread=mad(z),plus_3=(z+power>=3).mean(),minus_3=(-z+power>=3).mean(),
            plus_5p8=(z+power>=5.8).mean(),minus_5p8=(-z+power>=5.8).mean()))
    a=pd.DataFrame(output)
    a.to_csv(HERE/'empirical.csv',index=False,float_format='%.9g')
    out=[]
    for d,t in aliases[aliases.extra&aliases.coverage.gt(.7)].groupby('divisor'):
        w=t.error**-2
        z=(t.depth*w).sum()/np.sqrt(w.sum())
        out.append(dict(divisor=d,n=len(t),period=trial['period']/d,
                        depth=(t.depth*w).sum()/w.sum(),err=w.sum()**-.5,z=z))
    pd.DataFrame(out).to_csv(HERE/'extra.csv',index=False,float_format='%.9g')
    print(a[a.reserve].round(3).to_string(index=False))
    for s,u in main.groupby('series'):
        def meas(t):
            w=t.error**-2
            mu=(t.depth*w).sum()/w.sum()
            Q=((t.depth-mu)**2*w).sum()
            return round(mu,2),round(w.sum()**-.5,2),round(chi2.sf(Q,len(t)-1),4)
        print(s,meas(u),meas(u[~u.held]))
if __name__=='__main__':run();analyze()
