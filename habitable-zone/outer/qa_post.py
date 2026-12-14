"""After the failed discovery gate, investigate annual aliases on spent observations only."""
from qa_scan import *
from scipy.stats import chi2
SEAL='240b527318ab5e668219ca1214b1b3640f4cda6859dde61b7c20d0102d0ae138'
def augment(s,mode):
    a=model(s);v=design(s,'primary');t=s.t
    year=2*np.pi*(t-2459000.)/365.25
    if mode=='full':a=model(s,'full');return a
    if mode=='indicators':return model(s,'indicators')
    if mode=='gp':return model(s,'gp103')
    if mode=='primary':return a
    columns=[]
    if mode in ('annual','annual2','climate','annual4','season'):
        h=dict(annual=1,annual2=2,annual4=4,climate=1,season=0)[mode]
        for j in range(1,h+1):columns.extend([np.sin(year*j),np.cos(year*j)])
    if mode in ('season','climate'):
        order=np.zeros(len(t))
        order[1:]=np.cumsum(np.diff(t)>45.)
        for k in np.unique(order)[1:]:
            if np.sum(order==k)>=3:columns.append((order==k).astype(float))
    if mode in ('weather','cubic','climate')and 'berv'in s.act:
        include=['berv','airmass','tlpeh2o','rv_drift_kms','wfpdrift_kms','drift']
        for key in include:
            if key not in s.act:continue
            y=s.act[key]
            if np.isfinite(y).sum()<.85*len(t)or np.nanstd(y)<1.e-10:continue
            y=np.nan_to_num((y-np.nanmedian(y))/np.nanstd(y))
            columns.append(y)
            if key=='berv'and mode in ['climate','cubic']:columns.extend([y**2,y**3])
    if mode=='competing':
        for p in [53.66029144,103.1,37.9]:columns.extend(template(t,p).T)
    if not columns:return a
    u=np.column_stack([v,*columns]);q,j,_=np.linalg.svd(whiten(a,u),full_matrices=False);a.q=q[:,j>j[0]*1.e-8];a.z=resid(a,s.y)
    return a
def mismatch(a,b):
    u=np.array([a['sin']-b['sin'],a['cos']-b['cos']])
    def cov(v):return np.array([[v['c11'],v['c12']],[v['c12'],v['c22']]])
    return u@np.linalg.inv(cov(a)+cov(b))@u
def joint_scan(ls,p):
    v=np.vstack([np.column_stack([mat(a,q)for q in p])for a in ls]);y=np.hstack([a.z for a in ls])
    cov=np.linalg.inv(v.T@v);B=cov@(v.T@y);z=v@B;Q=z@z;data=[]
    for j,u in enumerate(p):
        i=slice(2*j,2*j+2);beta=B[i];var=cov[i,i];k=np.linalg.norm(beta)
        data.append(dict(period=u,K=k,err=np.sqrt(beta@var@beta)/k,Q=np.sqrt(beta@np.linalg.solve(var,beta)),Qboth=np.sqrt(Q)))
    space=np.hstack([np.linalg.qr(v[:,:2])[0].T@np.linalg.qr(v[:,2:])[0]])
    return data,np.linalg.svd(space,compute_uv=False)
def generate():
    stars,d=dataset(SEAL)
    modes='primary gp annual annual2 annual4 season indicators weather cubic climate competing'.split()
    p1=num(read(QA/'results/peaks.csv')[0]['period']);p2=num(next(q for q in read(QA/'results/stress.csv')if q['mode']=='gp103')['peak_P'])
    periods=[p1,p2]
    rows=[];two=[];profiles=[];local=[];dis=[]
    for mode in modes:
        groups=[augment(stars[k,'primary'],mode)for k in ['SO','DR1','IR']]
        for p in periods:
            q=estimate(groups[:2],p);r=estimate(groups[2:],p);s=estimate(groups,p)
            tx=transfer(groups[2],groups[:2],p)
            dv=mismatch(q,r)
            rows.append(dict(mode=mode,P=p,Q=q['Q'],K=q['K'],e=q['Kerr'],phi=q['phase'],IRfree=r['Q'],IRK=r['K'],IRKerr=r['Kerr'],IRproj=tx['signed_K'],IRerr=tx['signed_err'],
                             IRz=tx['z'],phase_diff=tx['dphase'],mismatch=dv,nominal_p2=chi2.sf(dv,2),joint_Q=s['Q'],joint_K=s['K']))
        for name,ls in [('SO',[groups[0]]),('DR1',[groups[1]]),('IR',[groups[2]]),('optical',groups[:2]),('joint',groups)]:
            a,b=joint_scan(ls,periods)
            for v in a:two.append(dict(arm=name,mode=mode,**v,rho1=b[0],rho2=b[1]))
            if mode=='primary':
                local_grid=np.geomspace(20.6,250.,4801)
                z=grid(ls,local_grid)
                for low,high in [(50.,80.),(83.,147.),(148.,250.)]:
                    mask=(z.p>=low)&(z.p<high);j=np.argmax(z.Q[mask])
                    local.append(dict(arm=name,lo=low,hi=high,p=z.p[mask][j],Q=z.Q[mask][j]))
        if mode=='primary':
            for a in groups:
                for key,v in a.s.act.items():
                    m=np.isfinite(v)
                    if m.sum()<12 or np.std(v[m])<1.e-10:continue
                    b=cut(a.s,m);b.y=(v[m]-np.mean(v[m]))/np.std(v[m]);b.name='diag';b.err[:]=0.;q=model(b)
                    profiles.append(dict(inst=a.s.name,proxy=key,R=np.corrcoef(v[m],a.s.y[m])[0,1],at71=estimate([q],p1)['Q'],at59=estimate([q],p2)['Q'],annual=estimate([q],365.25)['Q']))
    for p in periods:
        for label,period in [('rotation/2',103.1/2),('QR',53.66029144),('one_year',365.25),('IR_weak',124.2659),('other',periods[1]if p==p1 else p1)]:
            for k in [1,2]:
                i=round((1./p-k/period)*365.25);f=k/period+i/365.25
                dis.append(dict(period=p,label=label,clock=period,k=k,n_year=i,alias=1./f,cycle_difference=(1./p-f)*1438.096251))
    return dict(coherence=rows,both=two,indicator=profiles,local=local,periods=dis)
if __name__=='__main__':
    x=generate();out=QA/'diagnostic';out.mkdir(exist_ok=True)
    for k,rows in x.items():
        f=out/(k+'.csv')
        if f.exists():
            if read(f)!=[{k:str(y)for k,y in z.items()}for z in rows]:raise ValueError(k)
        else:write(f,rows)
    for v in x['coherence']:
        if v['mode']in ('primary','gp','annual2','cubic','climate','competing'):print(v['mode'],np.round([v[k]for k in ['P','Q','K','IRproj','IRerr','IRz','mismatch','nominal_p2','joint_Q']],4))
