"""Frozen ground clocks, in BJD TDB. No ground observations or dates used."""
from tt_joint import *
from tt_ground_controls import IDS,G
from scipy.optimize import least_squares
N0,N1=-180,120
def fisher(blocks,shifts,D,w,h,dep):
    # Expected rather than observed information. The observed Hessian is indefinite
    # for weaker aliases near local boundaries. Profile depth and each baseline.
    info=np.zeros((len(D)+1,len(D)+1))
    for a,z,J in zip(blocks,shifts,D.T):
        t=a.x*a.lim;X=np.stack([np.ones(len(t)),a.x,a.x**2],axis=1)
        q=lambda x:np.clip(.5+(.5*w-abs(t-x))/h,0.,1.)
        S=np.column_stack([q(z),dep*(q(z+.25)-q(z-.25))[:,None]*J/.50])
        Z=(S-X@(a.mp@(X.T@S)))/a.sp
        info+=Z.T@Z
    assert np.linalg.eigvalsh(info).min()>0
    return np.linalg.inv(info)[1:,1:]
def control(r):
    i=r['id'];data=[x for x in gzrows(V/'events.csv.gz')if x['id']==i and x['strict']=='1']
    n,y,s=np.array([[float(z[k])for z in data]for k in ['cycle','dt','err']])
    f=float(next(q['freq']for q in read(V/'alternates.csv')if q['id']==i and int(q['index'])==0))
    for label,F in [('line',0.),('sin0',120.*f)]:
        v=np.zeros(2)if not F else np.array([0.,0.,0.,0.,F])
        Z=offsets(v,n)[1][:len(v)-(F!=0.)]
        v[:len(Z)]=np.linalg.lstsq(Z.T/s[:,None],y/s,rcond=None)[0]
        result=least_squares(lambda x:(y-offsets(x,n)[0])/s,v,jac=lambda x:-offsets(x,n)[1].T/s[:,None])
        assert result.success
        cov=np.linalg.inv(result.jac.T@result.jac)*max(1.,result.fun@result.fun/(len(n)-len(v)))
        yield label,result.x,cov,float(r['width']),float(r['ing']),float(r['dep'])
def target():
    row,blocks=get_inputs()
    available=[z for z in read(V/'joint.csv')if z['mode']=='PDC'and int(z['valid'])]
    for family in ['line']+[f'sin{k}'for k in range(8)]:
        linear=family=='line';subset=available if linear else [z for z in available if int(z['branch'])==int(family[-1])]
        field='zero'if linear else 'peak'
        q=max(subset,key=lambda z:float(z[field]))
        w,h=float(q['width']),float(q['ingress']);b=curve(surface(blocks,w,h))
        if linear:
            a=max([estimate(b,p)for p in [[0.,0.],[12.,30.],[-10.,-30.]]],key=lambda z:z.score);x=a.x
        else:x=np.array([float(q[i])for i in ['offset','slope','A','B']]+[float(q['freq'])*120.])
        v,D=offsets(x,b.n);score,dep,grad,val=b.eval(v)
        assert abs(score-float(q[field]))<1.e-5
        yield family,x,fisher(blocks,v,D,w,h,dep),w,h,dep
def run():
    if (G/'lock.json').exists():raise FileExistsError('frozen')
    forecasts=[];estimates={};physical=gzrows(G/'propagation.csv.gz')
    for i,(t,name,g)in IDS.items():
        r=next(z for z in read(V/'fits.csv')if z['id']==i);T=float(r['epoch_bjd']);P=float(r['period'])
        n=np.arange(N0,N1+1) if i==ID else np.arange(math.floor((2456730.-T)/P),math.ceil((2461630.-T)/P)+1)
        epochs=T+P*n;models=list(target()if i==ID else control(r))
        selected='line'if i=='TT001'else 'sin0'
        def push(key,dt,sig):
            assert np.all(np.isfinite(sig+dt))
            forecasts.extend(dict(id=i,tic=t,model=key,n=int(k),reference_bjd=ref,offset_min=offset,center_bjd=ref+offset/1440.,sigma_min=err)for k,ref,offset,err in zip(n,epochs,dt,sig))
        estimates[i]=dict(tic=t,name=name,period=P,t0=T,primary=selected,models={});ei=estimates[i]
        err={}
        for key,x,C,w,h,d in models:
            dt,J=offsets(x,n);sig=np.sqrt(4.**2+1.5**2*np.sum(J*(C@J),axis=0))
            err[key]=sig
            ei['models'][key]=dict(x=x.tolist(),cov=C.tolist(),fwhm_min=w,ingress_min=h,depth_ppm=d)
            push(key,dt,sig)
            print(i,key,round(dt.min(),2),round(dt.max(),2),round(np.min(sig),2),round(np.median(sig),2),round(np.max(sig),2))
        push('catalog',np.zeros(len(n)),err['line'])
        if i==ID:
            for k in range(18):
                rows=[z for z in physical if int(z['index'])==k];assert [int(z['n'])for z in rows]==n.tolist()
                push('orbit%02d'%k,np.array([float(z['offset_min'])for z in rows]),err['sin0'])
    assert sum(q['id']==ID for q in forecasts)==(N1-N0+1)*28
    (G/'parameters.json').write_text(json.dumps(estimates,indent=2,sort_keys=True)+'\n')
    write(G/'predictions.csv.gz',forecasts)
    print('forecasts',len(forecasts))
if __name__=='__main__':run()
