"""TIC 441158994 event profile diagnostics on the four TX discovery visits only."""
from tx_fit import *
from tt_joint import surface,curve
from scipy.special import logsumexp
from scipy.optimize import minimize
CODEX='e0f67bfc829b0e057ceb7adf560cf7a4f968d4f4343ca59206ccfbebb2789834'
def make_blocks(tid,id):
    target=next(z for z in read(X/'objects.csv')if z['id']==id);assert tid==target['tic']
    t0=float(target['epoch_bjd']);p=float(target['period']);w=float(target['hours'])*60.;dep=float(target['depth_ppm']);out=[];gaps=[]
    other=[r for r in read(X/'objects.csv')if r['tic']==tid and r['id']!=id]
    for q in authorize(CODEX):
        if q['tic']!=tid:continue
        meta,(tt,y,s)=loadone(q)
        tt=tt+2457000.;good=np.isfinite(tt+y+s)&(y>0.)&(s>0.)
        for z in other:
            po=float(z['period']);eo=float(z['epoch_bjd'])
            good&=abs((tt-eo+.5*po)%po-.5*po)>.20
        t=tt[good];y=y[good].astype(float);s=s[good].astype(float)
        f=(y/np.median(y)-1.)*1.e6;a=(s/np.median(s)-1.)*1.e6/max(.1,float(q['crowd']))
        valid=np.diff(t)*1440.<2.12
        sp=robust(np.diff(f)[valid])/math.sqrt(2.);ss=robust(np.diff(a)[valid])/math.sqrt(2.)
        for k in range(math.ceil((t[0]-t0)/p),1+math.floor((t[-1]-t0)/p)):
            ref=t0+p*k;delta=(t-ref)*1440.;b=block(delta,f,a,sp,ss,dep,w,0.,3.1*w+140.)
            if b is None or min(abs(delta))>70.:
                gaps.append(dict(id=id,sec=q['sector'],cycle=k,epoch=ref,nearest_min=min(abs(delta))));continue
            b.sec=int(q['sector']);b.cycle=k;b.tc=ref;out.append(b)
    return target,out,gaps
def best_profiles(r,blocks):
    width=float(r['hours'])*60.;cand=[]
    for w0 in np.linspace(.73,1.21,10):
        for h0 in [.055,.105,.16,.24,.32]:
            w=width*w0;h=max(7.,w*h0);d=surface(blocks,w,h)
            pred=float(r['depth_ppm'])
            for ch,title in [(0,'pdc'),(2,'sap'),(4,'affine')]:
                q=curve(d,ch);A=d.table[:,:,ch];B=d.table[:,:,ch+1]
                idx=np.argmax(A-.5*pred*B,axis=0)
                dt=d.grid[idx]
                def neg(x):
                    sc,dep,g,_=q.eval(x)
                    return -.5*sc,-.5*g
                fit=minimize(neg,dt,jac=True,method='L-BFGS-B',bounds=[(-199.,199.)]*len(dt))
                score,dep,_,_=q.eval(fit.x)
                if dep<=0.:continue
                cand.append(NS(channel=title,width=w,ingress=h,d=d,c=ch,score=score,dep=dep,dt=fit.x,success=fit.success))
    rows=[]
    for channel in ['pdc','sap','affine']:
        v=max([c for c in cand if c.channel==channel and c.success],key=lambda q:q.score)
        d=v.d;c=v.c
        for k,b in enumerate(blocks):
            A,B=d.table[:,k,c],d.table[:,k,c+1]
            prior=1./(.25*v.dep)**2
            g=.5*((A+v.dep*prior)**2/(B+prior)-v.dep**2*prior-np.log1p(B/prior))
            prob=np.exp(g-logsumexp(g));lo,med,hi=np.interp([.158655,.5,.841345],np.cumsum(prob)-prob*.5,d.grid)
            j=np.argmax(g);z=A[j]/np.sqrt(B[j])
            rows.append(dict(id=r['id'],tic=r['tic'],channel=channel,sector=b.sec,cycle=b.cycle,nominal=b.tc,epoch=b.tc+med/1440.,offset=med,lo=lo,hi=hi,sigma=max(1.,.5*(hi-lo)),depth=A[j]/B[j],error=1./np.sqrt(B[j]),z=z,peak=d.grid[j],peak_joint=v.dt[k],width=v.width,ingress=v.ingress,groupdepth=v.dep,score=v.score,edge_prob=prob[abs(d.grid)>186.].sum()))
    return rows
def run():
    events=[];gaps=[]
    for id,tid in [('TX073','441158994'),('TX074','441158994'),('TX013','101948569')]:
        r,bb,blank=make_blocks(tid,id);gaps+=blank
        results=best_profiles(r,bb);events.extend(results)
        for z in results:
            if z['channel']=='pdc':print(z['id'],z['sector'],z['cycle'],*[round(z[k],2)for k in ['offset','sigma','z','depth','width','ingress','peak_joint']],flush=True)
    write(X/'both.csv',events)
    if gaps:write(X/'gaps.csv',gaps)
if __name__=='__main__':run()
