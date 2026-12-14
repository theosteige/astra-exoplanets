"""Additional blind forecast for a subthreshold discovery feature. Uses historical D and dates only."""
from uv_results import *
from uv_replay import DISC
from wx_meta import W
WOLF='u03';CAL='u00'
FORMS={'wolf-primary':(WOLF,1),'wolf-harmonic':(WOLF,3),'control-433b':(CAL,0)}
def decide(mode):
    if mode not in FORMS:raise ValueError('fixed forecast')
    k,rank=FORMS[mode]
    if not rank:return CLOCK[k][0]
    return num(next(q for q in read(UV/'results/tops.csv.gz')if q['id']==k and int(q['rank'])==rank)['P'])
def means(k,r):
    u=defaultdict(list)
    for z in r:
        if z['id']==k:u[z['night']].append(z['bjd'])
    return np.array([np.mean(u[t])for t in sorted(u)])
def X(t,k,mode='nominal'):
    cols=[np.ones(len(t)),(t-np.mean(t))/YR]
    if k==CAL:
        # Condition the control on known nuisance clocks including the temporal long-period trend.
        for p in CLOCK[k][1:]+ROT[k]:cols.append(signal(t,p))
    else:
        if mode not in ('line','offset'):
            cols.append(signal(t,86.2));cols.append(signal(t,371.8))
        if mode in ('activity','strong'):
            for v in [43.1,86.2/3.]:cols.append(signal(t,v))
        if mode=='strong':
            for v in [29.53059,27.32166]:cols.append(signal(t,v))
    if mode=='offset':cols=cols[:1]
    return np.column_stack(cols)
def wave(t,p,ph):
    return np.cos(2.*np.pi*(t-REF)/p-ph)
def calc(s,p,u):
    k=s.id;a=model(s,omit=p if k==CAL else None)
    res=grid(a,[p]);beta=np.array([res.bc[0],res.bs[0]]);angle=res.phase[0];amp=res.amp[0]
    t=s.t;th=2.*np.pi*(t-REF)/p-angle
    deriv=np.c_[np.cos(th),amp*np.sin(th),amp*np.sin(th)*(t-REF)*2.*np.pi/(p*p)]
    J=project(a,deriv);r=a.r-amp*J[:,0];variance=max(1.,r@r/(a.dof-3));cov=np.linalg.inv(J.T@J)*variance
    sig=np.sqrt(np.diag(cov));epoch=REF+angle*p/(2.*np.pi)
    phase=np.c_[np.zeros(len(u)),-np.ones(len(u))/(2.*np.pi),-(u-REF)/(p*p)]
    sd=np.sqrt(np.einsum('ij,jk,ik->i',phase,cov,phase))
    return dict(id=k,P=p,K=amp,phase_ref=angle,ref=REF,rv_maximum=epoch,formal_err_K=sig[0],formal_err_phi=sig[1],formal_err_P=sig[2],
               phase_rms=np.sqrt(np.mean(sd*sd)),phase_max=max(sd),scale=variance**.5,covariance_K_phi_P=cov.tolist())
def families(s,r):
    p=r['P'];k=s.id;phi=r['phase_ref']
    a=model(s,omit=p if k==CAL else None)
    rows=[];phase_pert=[]
    mids=np.median(s.t)
    for name,mask in [('first',s.t<=mids),('last',s.t>mids),('odd',np.arange(len(s.t))%2==0),('even',np.arange(len(s.t))%2==1),('no-k',s.era!='Ck'),('no-j',s.era!='Cj'),('no-h',s.era!='H03')]:
        if sum(mask)<20:continue
        sub=restrict(s,mask);b=model(sub,omit=p if k==CAL else None);res=sign(b,p,phi);z=grid(b,[p])
        phase_pert.append(dict(test=r['test'],mode=name,n=sum(mask),**res,phase_offset=((z.phase[0]-phi)/(2*np.pi)+.5)%1.-.5))
    if k==WOLF:
        T=np.ptp(s.t);window={'rotation':86.2,'rotation-2':43.1,'rotation-3':86.2/3.,'yearlike':371.8,'moon':29.53059,'month':27.32166,'year':YR}
        for name,w in window.items():
            for harmonic in [1.,-1.,0.]:
                f=abs(1./w+harmonic/YR)
                if f<1.e-8:continue
                v=1./f;h=project(a,signal(s.t,p));signal0=project(a,signal(s.t,v))
                sv=np.linalg.svd(signal0,compute_uv=False)
                if min(sv)<1.e-7:continue
                q=np.linalg.qr(signal0)[0];m=np.linalg.qr(h)[0]
                corr=np.linalg.svd(m.T@q,compute_uv=False).max()
                qdata=grid(a,[v])
                rows.append(dict(test=r['test'],carrier=name,side=harmonic,period=v,df_cycles=abs(1./p-f)*T,
                        max_correlation=corr,carrier_fraction=qdata.fraction[0]))
    return rows,phase_pert
def predictions():
    D=audit_D(DISC);_,res=discoverable();prep=[];recs=[];leverage=[];alias=[];influence=[];pred=[]
    for tag,(k,rank)in FORMS.items():
        s=pack(D,k);p=decide(tag);u=means(k,res);r=dict(test=tag,**calc(s,p,u));prep.append(r)
        h=wave(u,p,r['phase_ref'])
        b,t=families(s,r);alias.extend(b);influence.extend(t)
        for v,q in zip(u,h):pred.append(dict(test=tag,id=k,night=int(v),bjd=v,unit=q,ms=r['K']*q))
        for mode in ['offset','line','nominal','activity','strong']:
            if k==CAL and mode not in ('nominal',):continue
            design0=X(u,k,mode);Q=np.linalg.qr(design0)[0];v=h-Q@(Q.T@h)
            for err in [2.5,3.,3.5,4.,5.,6.]:
                z=r['K']*np.sqrt(v@v)/err
                leverage.append(dict(test=tag,model=mode,assumed_per_night=err,n=len(u),dof=len(u)-len(Q.T)-1,
                    z=z,sigma=err/np.sqrt(v@v),attenuation=np.exp(-.5*(2.*np.pi*r['phase_rms'])**2),effective_z=z*np.exp(-.5*(2.*np.pi*r['phase_rms'])**2)))
    for row in res:
        for q in prep:
            if q['id']!=row['id']:continue
            y=wave(row['bjd'],q['P'],q['phase_ref'])
            recs.append(dict(test=q['test'],id=row['id'],recno=row['recno'],Star=row['Star'],bjd=row['bjd'],night=row['night'],unit=y,ms=q['K']*y))
    return prep,dict(predictions=pred,records=recs,sampling=leverage,window=alias,influence=influence)
def run():
    if (W/'forecast.json').exists():raise FileExistsError
    prep,out=predictions();jwrite(W/'models.json',prep)
    for name,r in out.items():write(W/(name+'.csv.gz'),r)
    for x in prep:
        print(x['test'],*[round(float(x[k]),6)for k in ('P','K','phase_ref','formal_err_P','formal_err_K','phase_rms','phase_max')])
        print([(q['model'],round(q['z'],2),round(q['effective_z'],2))for q in out['sampling'] if q['test']==x['test']and q['assumed_per_night']==3.5])
        print([(q['mode'],round(q['z'],2),round(q['phase_offset'],3))for q in out['influence']if q['test']==x['test']])
    for q in sorted(out['window'],key=lambda x:-x['max_correlation'])[:5]:
        print(q['test'],q['carrier'],q['side'],round(q['max_correlation'],3))
if __name__=='__main__':run()
