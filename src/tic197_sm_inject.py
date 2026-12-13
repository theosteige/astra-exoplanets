"""Finite, nonlinear SkyMapper injections. Absorbability depends on direction,
color, contrast, host and astrometric trajectory. No prior on sky locations.
"""
from tic197_sm import *
def one(v,r,ang,amp,sky,idx=0):
    east,north=r*np.cos(ang),r*np.sin(ang)
    if sky:
        if idx:
            p0=star(2026.60,BID);p=star(v.frame.year,BID)
            shift=skypos(np.array([p0[0]]),np.array([p0[1]]),*p)[0]
        else:shift=v.shift
        east+=shift[0];north+=shift[1]
    base=v.p[idx*3+1:idx*3+3]
    template=v.model(east,north,idx)[0]
    sig=template*amp
    deriv=estimate(v.frame,sig)
    x=deriv.p[idx*3+1:idx*3+3]
    dn,dd,resp=v.measure(east,north,idx)
    vn,vd,inj=deriv.measure(east+base[0]-x[0],north+base[1]-x[1],idx)
    return [float(a[0])for a in (dn,dd,vn,vd,resp,inj)]+[v.stat['rms'],deriv.stat['rms'],int(deriv.stat['success'])]
def test(r,amp,sky,nangle=8,idx=0):
    z=fitsm('riz')
    angles=[0.] if not r else list(np.arange(nangle)*2.*np.pi/nangle)
    rows=[]
    for j,ang in enumerate(angles):
        d=np.array([one(v,r,ang,amp,sky,idx)for v in z])
        assert (d[:,-1]>0).all()
        a,b,u,v,R,H,O,I,_=d.T
        wt=1./np.maximum(1.,O)**2
        d0=(a@wt)/(b@wt);d1=(u@wt)/(v@wt)
        err=1./np.sqrt(v@wt)
        row=dict(star='AB'[idx],sky=sky,r=r,ang=ang*180./np.pi,amp=amp,base=d0,after=d1,rec=(d1-d0)/amp,
           inc_sig=(d1-d0)/err,sig=d1/err,err=err,response=R.mean(),inj=H.mean(),rms=I.mean())
        rows.append(row)
    return rows
def run():
    rows=[]
    start=time.monotonic()
    for starid in [0,1]:
        for sky in [True,False]:
            for radius in ([0.,.5,1.,1.25,1.5,2.,3.] if sky else [.5,.75,1.,1.5,2.,3.]):
                for amp in ([.0217,.01]if not starid else [.05]):
                    new=test(radius,amp,sky,8,starid)
                    rows.extend(new)
                    pd.DataFrame(rows).to_csv(SM/'finite_injections.csv',index=False)
                    t=pd.DataFrame(new)
                    print(starid,sky,radius,amp,round(time.monotonic()-start,1),'min med max',np.round([t.rec.min(),t.rec.median(),t.rec.max(),t.sig.min(),t.sig.max()],3),flush=True)
if __name__=='__main__':run()
