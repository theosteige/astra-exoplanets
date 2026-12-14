"""Conditional date-level power including finite forecast precision and competing frequencies."""
from xm_roles import *
OPT={G12:{'HN':2.1,'VIS':2.8,'MX':1.9},G35:{'VIS':5.,'IRD':7.},G97:{'VIS':3.0},G46:{'VIS':4.},T12:{'NEID':3.6,'MX':2.},L31:{'HPF':8.6}}
CLOCKS={G12:[9.647849,12.761418],G35:[203.109,203.109/2,203.109/3,203.109/4,2354.],G97:[2965.],G46:[3459.],T12:[10.8945,18.8027,32.509],L31:[3.71778]}
ROT={G12:85.,G35:87.,G97:56.,G46:32.9,T12:44.6,L31:114.}
def matrix(a,k,stage,stressed):
    items=defaultdict(list)
    for t in a:
        if t['host']==k and t['role']==stage and not t['aux']:items[(t['inst'],t['night'])].append(num(t['bjd']))
    data=sorted([(np.mean(v),s[0])for s,v in items.items()])
    t=np.asarray([v[0]for v in data]);inst=np.asarray([v[1]for v in data])
    cols=[];sig=np.array([OPT[k][name]for name in inst])
    for name in sorted(set(inst)):
        u=(inst==name).astype(float);x=u>0
        cols.append(u)
        if sum(x)>5:cols.append(u*(t-t[x].mean())/np.ptp(t[x]))
        if name=='MX':
            group=np.cumsum(np.r_[0.,np.diff(t)>15.])
            for i in np.unique(group)[1:]:
                if np.sum(group==i)>=3:cols.append(u*(group==i))
    for p in CLOCKS[k]+([ROT[k],ROT[k]/2.]if stressed else[]):
        phase=2*np.pi*(t-2459000.)/p
        cols.extend([np.cos(phase),np.sin(phase)])
    mat=np.column_stack(cols)/sig[:,None];U,s,_=np.linalg.svd(mat,full_matrices=False);U=U[:,s>1.e-6*s[0]]
    return t,sig,U
def influence(t,sig,U,p,ph,center):
    angle=2*np.pi*(t-center)/p
    b=np.column_stack([np.cos(angle),np.sin(angle)])/sig[:,None];h=b-U@(U.T@b)
    d=np.column_stack([-np.sin(angle),np.cos(angle)])*((t-center)/np.ptp(t)/sig)[:,None];d-=U@(U.T@d)
    return h@ph,d@ph
def run():
    if (XM/'allocation.json').exists():raise RuntimeError('frozen')
    pairs,a=register()
    rows=[];stars={x['hostname']:x for x in read(XM/'priority.csv')}
    for k in TARGETS:
        host=stars[k];m=num(host['st_mass'])
        for stressed in (0,1):
            A=matrix(a,k,'D',stressed);B=matrix(a,k,'R',stressed);t=A[0]
            center=np.mean(t);ph=np.array([np.cos(np.pi*np.arange(64)/64),np.sin(np.pi*np.arange(64)/64)])
            y=[]
            for p in np.geomspace(num(host['pin']),num(host['pout']),194)[1:-1]:
                W,dW=influence(*A,p,ph,center);V,_=influence(*B,p,ph,center)
                k1=K(1.,p,m)
                # Local Fisher timing uncertainty after free sine and cosine in discovery.
                U=np.linalg.qr(W[:,[0,32]])[0]
                w=np.linalg.norm(dW-U@(U.T@dW),axis=0)*k1
                # First-order phase error across a typical testing baseline.
                gap=np.sqrt(np.mean((B[0]-center)**2))
                y.extend(zip(np.linalg.norm(W,axis=0)*k1,np.linalg.norm(V,axis=0)*k1,1./np.maximum(w,1.e-9)*gap/np.ptp(t)/(2*np.pi)))
            y=np.asarray(y)
            for mass in [1.,3.,5.,10.]:
                d,r=y[:,0]*mass,y[:,1]*mass;u=y[:,2]/mass
                ok=(d>=6)&(r>=3.)&(u<.15)
                rows.append(dict(host=k,stress=stressed,noise=json.dumps(OPT[k],sort_keys=True),mass=mass,D=len(t),R=len(B[0]),freeD=len(t)-A[2].shape[1],freeR=len(B[0])-B[2].shape[1],spanD=np.ptp(t),spanR=np.ptp(B[0]),power_D=np.median(d),p10_D=np.quantile(d,.1),power_R=np.median(r),p10_R=np.quantile(r,.1),rms_cycle=np.median(u),n=len(y),both=np.mean(ok),extra_noise=np.mean((d>=9)&(r>=4.5)&(u<.10))))
            print(k,stressed,[[m,round(u['power_D'],1),round(u['power_R'],1),round(u['rms_cycle'],3),round(u['both'],2),round(u['extra_noise'],2)]for m,u in zip([3,5,10],rows[-3:])])
    write(XM/'power.csv',rows)
if __name__=='__main__':run()
