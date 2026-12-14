"""Exploratory signed template search around integer TTV aliases on TT088."""
from co_series import *
SCALES=[-10.,-5.,-2.,-1.,0.,2.,6.]
WIDTH=[144.,228.,318.]
def bands(axis):
    t0,p,a,b,f=sine();out=[]
    # Fractional half-width .0017, TTV-frequency error is much smaller.
    n=math.ceil(.0017*(axis[-1]-axis[0])*MIN/BIN)
    for j in [2,3,4,5]:
        for sign in [1,-1]:
            per=j*p/(1.+sign*f)
            q=per*(1.+np.linspace(-.0017,.0017,2*n+1))
            out.append((j,sign,q))
    return out
def calc(axis,mat,periods,w):
    pp=np.ascontiguousarray(periods*MIN/BIN,dtype=np.float64)
    res=np.zeros((len(pp),4,6));count=library()(len(mat),mat,len(pp),pp,int(np.ceil(w/BIN)),res)
    assert count>0
    return res,count
def check(mat,res,periods):
    for n in range(0,len(periods),67):
        period=periods[n]*MIN/BIN
        for r,(z,idx,dep,sig,k,part)in enumerate(res[n]):
            if not z:continue
            sgn=1. if r<2 else -1.
            at=(np.floor(np.arange(0.,len(mat),period)+.5).astype(int)+int(idx));use=at[at<len(mat)]
            a=mat[use];u,v=a.sum(axis=0,dtype=float)
            assert abs(z-sgn*u/math.sqrt(v))<.0001
            assert np.count_nonzero(a[:,1])==int(k)
def search(pieces):
    top=[];volume=[];allgrids=[]
    for w in WIDTH:
        for scale in SCALES:
            axis,mat=tables(pieces,w,scale)
            bank=bands(axis);periods=np.concatenate([q for j,s,q in bank]);res,count=calc(axis,mat,periods,w)
            check(mat,res,periods);imax=0
            for j,s,pp in bank:
                loc=res[imax:imax+len(pp)];imax+=len(pp)
                for sign,start in [(1,0),(-1,2)]:
                    ranked=loc[:,start:start+2,0]
                    keep=[]
                    for k in np.argsort(-ranked.ravel())[:max(1000,len(pp))]:
                        i,rank=divmod(k,2);z,x,dep,se,n,part=loc[i,start+rank]
                        if z<=0.:break
                        p=pp[i];ep=axis[int(x)]
                        if any(abs(math.remainder(ep-z0,p))*MIN<1.4*w for z0 in keep):continue
                        keep.append(ep)
                        top.append(dict(sign=sign,j=j,side=s,width=w,scale=scale,rank=len(keep),period=p,warp_epoch_btjd=ep,snr=z,depth=dep,err=se,n=int(n),largest=part))
                        if len(keep)>=6:break
            volume.append(dict(width=w,scale=scale,profiles=count,periods=len(periods),step_min=BIN,bands=len(bank)))
            print('grid',w,scale,count,round(np.max(res[:,0,0]),2),round(np.max(res[:,2,0]),2),flush=True)
    top.sort(key=lambda r:-r['snr']);write(O/'best.csv',top);write(O/'volume.csv',volume)
    print('profiles',sum(q['profiles']for q in volume),'period trials',sum(q['periods']for q in volume))
def controls(raw):
    data=[]
    for sign in [1.,-1.]:
        for depth in [650.,1200.,1800.]:
            P=65.854;ep=1844.708;w=228.;scale=-2.
            a=corrected(raw,inject=(ep,P,scale,w,sign*depth))
            x,m=tables(a,w,scale);bank=bands(x)
            q=next(p for j,s,p in bank if j==4 and s==-1)
            res,count=calc(x,m,q,w);idx=0 if sign>0 else 2
            i=np.argmax(res[:,idx,0]);z,u,d,y,n,k=res[i,idx]
            de=math.remainder(x[int(u)]-ep,P);drift=(q[i]-P)*(x[-1]-x[0])/P
            data.append(dict(sign=sign,input_ppm=depth,P=P,ep=ep,width=w,scale=scale,period=q[i],within_min=de*MIN,drift_min=drift*MIN,z=z,depth=d,n=n,hit=int(abs(de)*MIN<.5*w and abs(drift)*MIN<w)))
    write(O/'injected.csv',data)
    print('injections',[(q['sign'],q['input_ppm'],q['hit'])for q in data],flush=True)
if __name__=='__main__':
    raw=source();controls(raw);search(corrected(raw))
